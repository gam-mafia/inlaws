library("inlaws")

near <- function(x, y, tol = 1e-7) {
  stopifnot(identical(dim(x), dim(y)),
            isTRUE(all.equal(x, y, tolerance = tol, check.attributes = FALSE)))
}

wrap <- function(x) (x + pi) %% (2 * pi) - pi

# Use a uniform proposal to keep the fitting fixture independent of the
# family's sampler and its random-number consumption.
draw_angles <- function(mu, kappa) {
  kappa <- rep_len(kappa, length(mu))
  y <- numeric(length(mu))
  pending <- seq_along(mu)
  while (length(pending)) {
    delta <- runif(length(pending), -pi, pi)
    accept <- log(runif(length(pending))) < -2 * kappa[pending] * sin(delta / 2)^2
    y[pending[accept]] <- wrap(mu[pending[accept]] + delta[accept])
    pending <- pending[!accept]
  }
  y
}

von_mises_log_density <- function(y, eta) {
  kappa <- exp(eta[, 2L])
  kappa * (cos(y - 2 * atan(eta[, 1L])) - 1) -
    log(2 * pi * besselI(kappa, 0, expon.scaled = TRUE))
}

set.seed(489)
n <- 280L
d <- data.frame(x = runif(n), z = runif(n),
                a = runif(n, -.12, .12), b = runif(n, -.15, .15))
d$y <- draw_angles(2 * atan(.25 + sin(2 * pi * d$x) + d$a),
                   exp(1.45 + sin(2 * pi * d$z) + d$b))
f <- von_mises()
form <- list(y ~ s(x, k = 7) + offset(a), ~ s(z, k = 7) + offset(b))
setup <- gam(form, family = f, data = d, fit = FALSE)

check_prediction <- function(fit) {
  pars <- fitted(fit)
  stopifnot(identical(colnames(pars), c("mu", "kappa")),
            all(is.finite(pars)), all(pars[, 1L] >= -pi & pars[, 1L] < pi),
            all(pars[, 2L] > 0))
  near(predict(fit, type = "response"), pars)
  near(predict(fit, type = "link"), fit$linear.predictors)
  newdata <- d[seq(2L, n, by = 3L), ]
  newdata$a <- newdata$a + .07
  newdata$b <- newdata$b - .05
  link <- predict(fit, newdata = newdata, type = "link", se.fit = TRUE)
  response <- predict(fit, newdata = newdata, type = "response", se.fit = TRUE)
  near(response$fit, cbind(2 * atan(link$fit[, 1L]), exp(link$fit[, 2L])))
  derivative <- cbind(2 / (1 + link$fit[, 1L]^2), response$fit[, 2L])
  near(response$se.fit, derivative * link$se.fit)
  near(as.numeric(logLik(fit)), sum(von_mises_log_density(fit$y, fit$linear.predictors)))
}

# Reconstruct the Laplace REML criterion in the original coefficient basis.
reml_score <- function(fit) {
  X <- predict(fit, type = "lpmatrix")
  ll <- f$ll(fit$y, X, coef(fit), fit$prior.weights, f, setup$offset, deriv = 1)
  S <- matrix(0, ncol(X), ncol(X))
  for (j in seq_along(setup$S)) {
    idx <- setup$off[j] - 1L + seq_len(ncol(setup$S[[j]]))
    S[idx, idx] <- S[idx, idx] + fit$sp[j] * setup$S[[j]]
  }
  rank <- sum(setup$rank)
  eig <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  log_det_S <- sum(log(eig[seq_len(rank)]))
  log_det_H <- 2 * sum(log(diag(chol(S - ll$lbb))))
  penalty <- drop(crossprod(coef(fit), S %*% coef(fit)))
  -ll$l + (penalty + log_det_H - log_det_S - (ncol(X) - rank) * log(2 * pi)) / 2
}

# Check that NCV scores the held-out likelihood and QNCV uses its quadratic
# approximation about the full-data predictors. Both use deletion predictions.
cv_score <- function(fit, idx = seq_along(fit$y), gamma = 1) {
  cv <- attr(fit$gcv.ubre, "eta.cv")
  eta <- fit$linear.predictors[idx, , drop = FALSE]
  y <- fit$y[idx]
  w <- fit$prior.weights[idx]
  stopifnot(identical(dim(cv), dim(eta)), all(is.finite(cv)),
            max(abs(cv - eta)) > .01)
  base <- sum(w * von_mises_log_density(y, eta))
  if (fit$method == "NCV")
    return(-gamma * sum(w * von_mises_log_density(y, cv)) - (1 - gamma) * base)
  ll <- f$ll(y, NULL, NULL, w, f, eta = eta, deriv = 1, ncv = TRUE)
  delta <- cv - eta
  h_delta <- vapply(1:2, function(j)
    rowSums(ll$l2[, f$tri$i2[j, ], drop = FALSE] * delta), numeric(length(idx)))
  -base - gamma * sum(delta * (ll$l1 + h_delta / 2))
}

methods <- c("REML", "NCV", "QNCV")
fits <- setNames(lapply(methods, function(method) {
  fit <- gam(form, data = d, family = f, method = method)
  stopifnot(identical(fit$method, method), length(fit$sp) == 2L,
            all(is.finite(fit$sp) & fit$sp > 0),
            identical(fit$outer.info$conv, "full convergence"),
            is.finite(fit$gcv.ubre))
  if (method == "REML") {
    near(as.numeric(fit$gcv.ubre), reml_score(fit))
  } else {
    stopifnot(identical(fit$optimizer, c("outer", "bfgs")),
              isTRUE(fit$family$qapprox == (method == "QNCV")))
    near(as.numeric(fit$gcv.ubre), cv_score(fit))
  }
  check_prediction(fit)
  fit
}), methods)
stopifnot(abs(fits$NCV$gcv.ubre - fits$QNCV$gcv.ubre) > 1e-4)

# Degrees enter through the model frame and are converted once for every
# smoothing criterion. The fit and its output use the same units as radians.
degrees <- d
degrees$y <- (d$y * 180 / pi) %% 360
for (method in methods) {
  fit <- gam(form, data = degrees, family = von_mises(period = 360), method = method)
  reference <- fits[[method]]
  stopifnot(identical(fit$method, method),
            identical(unname(model.response(model.frame(fit))), degrees$y))
  near(fit$y, reference$y, tol = 1e-12)
  near(fit$sp, reference$sp, tol = 1e-5)
  near(as.numeric(fit$gcv.ubre), as.numeric(reference$gcv.ubre), tol = 1e-5)
  near(as.numeric(logLik(fit)), as.numeric(logLik(reference)), tol = 1e-5)
  near(fitted(fit), fitted(reference), tol = 1e-5)
  near(residuals(fit, type = "response"), residuals(reference, type = "response"), tol = 1e-5)
  check_prediction(fit)
}

explicit_radians <- gam(form, data = d, family = von_mises(period = 2 * pi), method = "REML")
near(explicit_radians$y, fits$REML$y)
near(fitted(explicit_radians), fitted(fits$REML))
for (invalid in list(0, -24, Inf, NA_real_, NaN, "360", numeric(0), c(24, 360), TRUE)) {
  failure <- tryCatch(von_mises(period = invalid), error = conditionMessage)
  stopifnot(is.character(failure), grepl("period", failure, fixed = TRUE))
}

bfgs <- gam(form, data = d, family = f, method = "REML", optimizer = c("outer", "bfgs"))
stopifnot(identical(bfgs$outer.info$conv, "full convergence"))
near(as.numeric(bfgs$gcv.ubre), reml_score(bfgs))
near(as.numeric(bfgs$gcv.ubre), as.numeric(fits$REML$gcv.ubre))

# For each local group, delete three rows and score on the fourth. Include
# zero and fractional weights in both the deleted and scored rows.
idx <- order(d$x)
score_rows <- seq(4L, n, by = 4L)
nei <- list(a = idx[-score_rows], ma = 3L * seq_along(score_rows),
            d = idx[score_rows], md = seq_along(score_rows), jackknife = FALSE)
d$w <- rep_len(c(0, .5, 1, 1.5, 2, 1, 1), n)
for (method in c("NCV", "QNCV")) {
  fit <- gam(form, data = d, family = f, method = method, nei = nei,
             weights = w, gamma = 1.15)
  stopifnot(identical(fit$method, method), length(fit$sp) == 2L,
            all(is.finite(fit$sp) & fit$sp > 0))
  near(as.numeric(fit$gcv.ubre), cv_score(fit, nei$d, gamma = 1.15))
}

for (method in c("NCV", "QNCV")) {
  linear <- list(y ~ x, ~ z)
  fit <- gam(linear, data = d, family = f, method = method,
             nei = list(jackknife = FALSE))
  near(as.numeric(fit$gcv.ubre), cv_score(fit))
  if (utils::packageVersion("mgcv") < "1.9.5") {
    failure <- tryCatch(gam(linear, data = d, family = f, method = method),
                        error = conditionMessage)
    stopifnot(is.character(failure),
              grepl("requires explicit nei with jackknife = FALSE", failure, fixed = TRUE))
  }
}

# The identity predictor can cross the seam without a jump in likelihood or
# residuals. Observations equivalent modulo 2*pi share the diagnostic branch.
d$y <- draw_angles(pi + 1.4 * (d$x - .5), 9)
d$y <- d$y + rep(c(-2 * pi, 0, 2 * pi), length.out = n)
clock <- d
clock$y <- d$y * 12 / pi
links <- c("identity", "log")
reference <- gam(list(y ~ x, ~ 1), data = d, family = von_mises(links))
fit <- gam(list(y ~ x, ~ 1), data = clock, family = von_mises(links, period = 24))
pars <- fitted(fit)
lp <- predict(fit, type = "link")
near(coef(fit), coef(reference))
near(pars, fitted(reference))
stopifnot(diff(range(pars[, 1L])) > 5, abs(diff(range(lp[, 1L]))) < 2,
          all(fit$y >= -pi & fit$y < pi))
near(fit$y, wrap(d$y))
near(pars[, 1L], wrap(lp[, 1L]))
delta <- wrap(d$y - pars[, 1L])
near(residuals(fit, type = "response"), delta)
near(residuals(fit, type = "deviance"), 2 * sqrt(pars[, 2L]) * sin(delta / 2))

if (requireNamespace("gratia", quietly = TRUE) &&
    exists("extend_family_distribution", envir = asNamespace("gratia"), inherits = FALSE)) {
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 91)
  qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 91)
  near(pit, f$cdf(fit$y, pars))
  near(qr, qnorm(pit))
  p_sim <- gratia::dharma_residuals(fit, n = 100L, seed = 92)
  stopifnot(length(p_sim) == n, all(p_sim >= 0 & p_sim <= 1),
            sqrt(mean((p_sim - pit)^2)) < .08)

  appraisal <- gratia::appraise(fit, method = "simulate", type = "deviance",
                                n_simulate = 5L, seed = 93)
  worm <- gratia::worm_plot(fit, method = "simulate", type = "pearson",
                            n_simulate = 5L, seed = 94)
  stopifnot(inherits(appraisal, "patchwork"), inherits(worm, "ggplot"))
  grDevices::pdf(file = NULL)
  tryCatch({
    print(appraisal)
    print(worm)
  }, finally = grDevices::dev.off())
}
