library("inlaws")

near <- function(x, y, tol = 1e-6) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
            all(abs(x - y) <= tol * pmax(1, abs(x), abs(y))))
}

mass <- function(y, trials, mu, phi, zi) {
  a <- mu * phi; b <- (1 - mu) * phi
  (1 - zi) * exp(lchoose(trials, y) + lbeta(y + a, trials - y + b) - lbeta(a, b)) +
    zi * (y == 0)
}

family <- zibeta_binomial()
stopifnot(inherits(family, "general.family"), family$nlp == 3L)
trials <- c(0L, 1L, 6L, 9L)
y <- c(0L, 0L, 2L, 9L)
par <- cbind(mu = c(.4, .25, .45, .68), phi = c(.7, 1, 5, 8), zi = c(.2, .4, .25, .3))
diagnostic <- family$gratia_diagnostics(par, c(1, 1, 2, 1), 1, cbind(y, trials - y), NULL)
for (i in seq_along(y)) {
  k <- seq.int(0, trials[i])
  pmf <- mass(k, trials[i], par[i, 1], par[i, 2], par[i, 3])
  near(sum(pmf), 1)
  near(diagnostic$cdf(y)[i], sum(pmf[k <= y[i]]))
  near(diagnostic$cdf_left(y)[i], sum(pmf[k < y[i]]))
  near(diagnostic$cdf_left(y + .5)[i], sum(pmf[k <= y[i]]))
  near(exp(diagnostic$cdf(y, log_p = TRUE, lower_tail = FALSE)[i]), sum(pmf[k > y[i]]))
  near(diagnostic$mean[i], sum(k * pmf))
  near(diagnostic$variance[i], sum((k - diagnostic$mean[i])^2 * pmf))
  if (trials[i] > 0) stopifnot(diagnostic$cdf(0)[i] > par[i, "zi"])
}
stopifnot(all(diagnostic$cdf_left(0) == 0), all(diagnostic$cdf_left(0, log_p = TRUE) == -Inf))
prob <- c(.99, .7, .6, .92)
quantile <- diagnostic$qf(prob)
stopifnot(all(diagnostic$cdf_left(quantile) < prob & prob <= diagnostic$cdf(quantile)))
near(diagnostic$qf(log1p(-prob), log_p = TRUE, lower_tail = FALSE), quantile)
set.seed(8353)
draw <- replicate(3000L, diagnostic$rd())
stopifnot(all(draw >= 0 & draw <= trials), all(draw == round(draw)))
near(rowMeans(draw == 0), diagnostic$cdf(0), .035)
near(rowMeans(draw), diagnostic$mean, .07)

# A rounded structural-zero probability still gives nonzero log-scale tails
# when the fitted predictor is available.
e <- cbind(qlogis(.35), log(6), 40)
tiny <- family$gratia_diagnostics(cbind(.35, 6, plogis(40)), 1, 1, cbind(0, 12), e)
ref_upper <- log1p(-mass(0, 12, .35, 6, 0)) + plogis(-40, log.p = TRUE)
near(tiny$cdf(0, log_p = TRUE, lower_tail = FALSE), ref_upper, 1e-10)
near(tiny$cdf(0, log_p = TRUE) / log1p(-exp(ref_upper)), 1, 1e-10)
stopifnot(tiny$cdf_left(0, log_p = TRUE) == -Inf)

# A count can equal the mixture mean while remaining away from the
# conditional saturated model. Its deviance residual must still contribute.
tied <- family$gratia_diagnostics(cbind(.5, 6, .5), 1, 1, cbind(2, 6), NULL)
stopifnot(tied$diagnostic_residuals(2, "response") == 0,
          tied$diagnostic_residuals(2, "deviance") > 0)

set.seed(7992)
n <- 480L
d <- data.frame(x = runif(n), z = runif(n), u = runif(n), m = sample(8:27, n, TRUE),
                a = runif(n, -.2, .2), b = runif(n, -.2, .2), c = runif(n, -.2, .2))
mu <- plogis(.2 + 1.4 * sin(2 * pi * d$x) + d$a)
phi <- exp(1.5 + 1.15 * cos(2 * pi * d$z) + d$b)
zi <- plogis(-.75 + 1.3 * sin(2 * pi * d$u) + d$c)
d$y <- rbinom(n, d$m, rbeta(n, mu * phi, (1 - mu) * phi))
d$y[runif(n) < zi] <- 0L
d$w <- sample(0:3, n, TRUE, prob = c(.02, .55, .35, .08))
form <- list(cbind(y, m - y) ~ s(x, k = 5) + offset(a), ~ s(z, k = 5) + offset(b),
             ~ s(u, k = 5) + offset(c))
idx <- as.vector(rbind(seq(2L, n, by = 2L), seq(1L, n, by = 2L)))
idx[2L] <- idx[1L]
ends <- seq(2L, n, by = 2L)
nei <- list(a = seq_len(n), ma = ends, d = idx, md = ends, jackknife = FALSE)
gamma <- 1.1
fit_model <- function(method, sp = NULL) {
  if (method == "REML") return(gam(form, data = d, family = family, method = method, sp = sp))
  gam(form, data = d, family = family, method = method, sp = sp, nei = nei, gamma = gamma)
}
fits <- lapply(c("REML", "NCV", "QNCV"), function(method) {
  fit <- fit_model(method)
  stopifnot(identical(fit$method, method), length(fit$sp) == 3L,
            all(is.finite(fit$sp) & fit$sp > 0), all(is.finite(fit$Vp)),
            is.finite(fit$gcv.ubre), identical(fit$outer.info$conv, "full convergence"))
  # An independently scored fixed-penalty fit checks that each method took
  # an optimization step with the requested criterion.
  fixed <- fit_model(method, sp = rep(1, 3))
  stopifnot(as.numeric(fit$gcv.ubre) < as.numeric(fixed$gcv.ubre) - .01)
  fit
})
fit <- fits[[1L]]
stopifnot(is.null(family$trials))
near(fit$family$trials, d$m)
pars <- fitted(fit)
stopifnot(identical(colnames(pars), c("mu", "phi", "zi")))
near(as.numeric(logLik(fit)), sum(log(mass(d$y, d$m, pars[, 1L], pars[, 2L], pars[, 3L]))))

# Reconstruct the Laplace REML score from the penalized coefficient Hessian.
setup <- gam(form, data = d, family = family, fit = FALSE)
X <- predict(fit, type = "lpmatrix")
S <- matrix(0, ncol(X), ncol(X))
for (j in seq_along(setup$S)) {
  block <- setup$off[j] - 1L + seq_len(ncol(setup$S[[j]]))
  S[block, block] <- S[block, block] + fit$sp[j] * setup$S[[j]]
}
rank <- sum(setup$rank)
log_det_S <- sum(log(eigen(S, symmetric = TRUE, only.values = TRUE)$values[seq_len(rank)]))
ll <- fit$family$ll(fit$y, X, coef(fit), fit$prior.weights, fit$family,
                    offset = fit$offset, deriv = 1L)
log_det_H <- 2 * sum(log(diag(chol(S - ll$lbb))))
penalty <- drop(crossprod(coef(fit), S %*% coef(fit)))
expected <- -ll$l + (penalty + log_det_H - log_det_S - (ncol(X) - rank) * log(2 * pi)) / 2
near(as.numeric(fit$gcv.ubre), expected, 1e-8)

# Reconstruct each held-out score for reordered and repeated trial totals.
for (b in fits[2:3]) {
  eta <- b$linear.predictors[idx, , drop = FALSE]
  held <- attr(b$gcv.ubre, "eta.cv")
  stopifnot(identical(dim(held), dim(eta)), all(is.finite(held)))
  delta <- held - eta
  score <- function(t) {
    e <- eta + t * delta
    -sum(log(mass(d$y[idx], d$m[idx], plogis(e[, 1L]), exp(e[, 2L]), plogis(e[, 3L]))))
  }
  if (b$method == "NCV") {
    expected <- gamma * score(1) + (1 - gamma) * score(0)
    near(as.numeric(b$gcv.ubre), expected, 1e-8)
  } else {
    h <- .01
    first <- (score(-2 * h) - 8 * score(-h) + 8 * score(h) - score(2 * h)) / (12 * h)
    second <- (-score(-2 * h) + 16 * score(-h) - 30 * score(0) + 16 * score(h) -
      score(2 * h)) / (12 * h^2)
    near(as.numeric(b$gcv.ubre), score(0) + gamma * (first + second / 2), 1e-8)
  }
}

# Check the optimizer's analytic gradients away from the optimum.
internal <- function(name) getFromNamespace(name, "mgcv")
Sl <- internal("Sl.setup")(setup)
Xr <- internal("Sl.initial.repara")(Sl, setup$X, both.sides = FALSE)
initial <- setup$family$preinitialize(setup)
rho <- c(-.6, -.4, .8)
criterion <- function(rho, method, deriv = 1L, start = NULL) {
  f <- initial$family
  f$qapprox <- method == "QNCV"
  internal("gam.fit5")(Xr, initial$y, rho, Sl, weights = initial$w,
    offset = setup$offset, family = f, scoreType = if (method == "QNCV") "NCV" else method,
    gamma = gamma, nei = if (method == "REML") NULL else nei, deriv = deriv,
    start = start, control = gam.control(epsilon = 1e-10))
}
for (method in c("REML", "NCV", "QNCV")) {
  score <- if (method == "REML") "REML" else "NCV"
  first <- paste0(score, "1")
  base <- criterion(rho, method, deriv = if (method == "REML") 2L else 1L)
  stopifnot(all(abs(base[[first]]) > .01))
  for (j in seq_along(rho)) {
    h <- .004
    step <- numeric(length(rho)); step[j] <- h
    nearby <- lapply(c(-2, -1, 1, 2), function(k)
      criterion(rho + k * step, method, start = base$coefficients))
    different <- function(which) {
      v <- lapply(nearby, `[[`, which)
      (v[[1L]] - 8 * v[[2L]] + 8 * v[[3L]] - v[[4L]]) / (12 * h)
    }
    near(base[[first]][j], different(score), 1e-4)
    if (method == "REML") near(base$REML2[, j], different(first), 2e-4)
  }
}

# Proportions with trial weights give the same model as grouped counts.
propform <- form
propform[[1L]] <- y / m ~ s(x, k = 5) + offset(a)
prop <- gam(propform, data = d, weights = m, family = family, method = "REML")
near(coef(prop), coef(fit), 1e-5)
near(prop$family$trials, d$m)
near(prop$prior.weights, rep(1, n))

# Positive case weights act like replication. Zero weights and zero totals do
# not contribute, while subset and missing-row removal keep the totals aligned.
linear <- list(cbind(y, m - y) ~ x + offset(a), ~ z + offset(b), ~ u + offset(c))
dz <- d
dz$y[3L] <- dz$m[3L] <- 0L
dz$w[4L] <- 0
dz$u[5L] <- NA_real_
keep <- setdiff(seq_len(n), c(2L, 5L))
weighted <- gam(linear, data = dz, subset = -2L, weights = w, family = family, method = "REML")
dr <- dz[rep(keep, dz$w[keep]), ]
replicated <- gam(linear, data = dr, family = family, method = "REML")
near(weighted$y, dz$y[keep])
near(weighted$family$trials, dz$m[keep])
near(weighted$prior.weights, dz$w[keep])
near(coef(weighted), coef(replicated), 1e-5)
near(as.numeric(logLik(weighted)), as.numeric(logLik(replicated)))
r <- weighted$family$gratia_diagnostics(fitted(weighted), weighted$prior.weights, 1,
  weighted$y, weighted$linear.predictors)
response <- dz$y[keep] - r$mean
positive <- dz$w[keep] > 0 & dz$m[keep] > 0
pearson <- numeric(length(keep))
pearson[positive] <- sqrt(dz$w[keep][positive]) * response[positive] / sqrt(r$variance[positive])
near(residuals(weighted, "response"), response)
near(residuals(weighted, "pearson"), pearson)
near(r$diagnostic_residuals(weighted$y, "pearson"), pearson)
near(sum(residuals(weighted, "deviance")^2), deviance(weighted))

p <- predict(fit, newdata = d[20:27, ], type = "response", se.fit = TRUE)
lp <- predict(fit, newdata = d[20:27, ], type = "link", se.fit = TRUE)
near(p$fit, cbind(plogis(lp$fit[, 1L]), exp(lp$fit[, 2L]), plogis(lp$fit[, 3L])))
near(p$se.fit, lp$se.fit * cbind(plogis(lp$fit[, 1L]) * plogis(-lp$fit[, 1L]),
  exp(lp$fit[, 2L]), plogis(lp$fit[, 3L]) * plogis(-lp$fit[, 3L])))
single <- data.frame(y = rep(0:1, 10L))
err <- tryCatch(gam(list(cbind(y, 1 - y) ~ 1, ~ 1, ~ 1), data = single,
  family = family, method = "REML"), error = identity)
stopifnot(inherits(err, "error"), grepl("singleton|at least two trials|identif", conditionMessage(err)))

if (requireNamespace("gratia", quietly = TRUE) &&
    exists("response_distribution", envir = asNamespace("gratia"), inherits = FALSE)) {
  distribution <- fit$family$gratia_diagnostics(pars, fit$prior.weights, 1, fit$y, fit$linear.predictors)
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 429)
  qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 429)
  stopifnot(length(pit) == n, all(pit >= distribution$cdf_left(d$y) - 1e-10),
            all(pit <= distribution$cdf(d$y) + 1e-10),
            all(pit[d$y == 0] < distribution$cdf(0)[d$y == 0]))
  near(qr, qnorm(pit))
  stopifnot(inherits(gratia::qq_plot(fit, method = "simulate", type = "deviance",
                                    n_simulate = 3, seed = 429), "ggplot"),
            inherits(gratia::worm_plot(fit, method = "simulate", type = "pearson",
                                      n_simulate = 3, seed = 429), "ggplot"))
  appraise <- gratia::appraise(fit, method = "simulate", type = "pearson",
                               n_simulate = 3, seed = 429)
  stopifnot(inherits(appraise, "patchwork"))
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  tryCatch(print(appraise), finally = invisible(grDevices::dev.off()))
  stopifnot(file.size(path) > 0)
  unlink(path)
  if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
    dh <- gratia::dharma_residuals(fit, n = 20, seed = 561)
    stopifnot(length(dh) == n, all(dh >= 0 & dh <= 1))
  }
}
