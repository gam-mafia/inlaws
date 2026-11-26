library("inlaws")

near <- function(actual, expected, tol = 1e-8) {
  stopifnot(length(actual) == length(expected),
            all(abs(actual - expected) <= tol * (1 + abs(expected))))
}

parameters <- function(eta) cbind(plogis(eta[, 1L]), exp(eta[, 2:3, drop = FALSE]))
reference_ll <- function(y, pars) {
  a <- pars[, 1L] * pars[, 2L]
  b <- (1 - pars[, 1L]) * pars[, 2L]
  kappa <- pars[, 3L]
  width <- 1 + 2*kappa
  cut <- kappa / width
  inside <- y > 0 & y < 1
  out <- numeric(length(y))
  out[y == 0] <- pbeta(cut[y == 0], a[y == 0], b[y == 0], log.p = TRUE)
  out[y == 1] <- pbeta(cut[y == 1], b[y == 1], a[y == 1], log.p = TRUE)
  out[inside] <- dbeta((y[inside] + kappa[inside]) / width[inside],
    a[inside], b[inside], log = TRUE) - log(width[inside])
  out
}

draw <- function(eta) {
  p <- parameters(eta)
  x <- rbeta(nrow(eta), p[, 1] * p[, 2], (1 - p[, 1]) * p[, 2])
  pmin(1, pmax(0, (1 + 2*p[, 3])*x - p[, 3]))
}

f <- extended_beta()
jet <- getFromNamespace(".xb_derivatives", "inlaws")
y <- c(0, .02, .44, .99, 1, 0, 1, .3, .7)
wt <- c(.8, 1, 1.7, .9, 2, 1, 1, .6, 0)
eta <- cbind(c(-1, -.3, .5, .2, .8, .2, .2, .4, 1000),
             log(c(4, 2, 7, 6, 5, 170, 170, 9, 1)),
             log(c(.34, .25, .08, .5, .4, 1e-10, 1e-10, 1e-20, 1)))
live <- wt > 0
reference <- numeric(length(y))
reference[live] <- reference_ll(y[live], parameters(eta[live, , drop = FALSE])) * wt[live]
full <- jet(y, eta, wt, order = 4L)
near(full$l0, reference)
near(full$l, sum(reference))
near(full$l0[8L], .6*dbeta(y[8L], plogis(.4)*9, plogis(-.4)*9, log = TRUE))
stopifnot(all(full$l0[6:7] < log(.Machine$double.xmin)), full$l0[9L] == 0)

# Compare the score to the independent likelihood and each higher tensor to
# finite differences of the preceding order. Cover every mixed derivative,
# both atoms, fractional and zero case weights, and the ordinary beta limit.
indices <- lapply(seq_len(4L), function(degree) {
  grid <- as.matrix(expand.grid(rep(list(1:3), degree)))
  keep <- if (degree == 1L) rep(TRUE, nrow(grid)) else
    rowSums(grid[, -1L, drop = FALSE] < grid[, -degree, drop = FALSE]) == 0L
  grid <- grid[keep, , drop = FALSE]
  grid[do.call(order, as.data.frame(grid)), , drop = FALSE]
})
derivative_at <- function(eta, degree) {
  if (degree) return(jet(y, eta, wt, order = degree)[[paste0("l", degree)]])
  out <- numeric(length(y))
  out[live] <- wt[live] * reference_ll(y[live], parameters(eta[live, , drop = FALSE]))
  matrix(out, ncol = 1L)
}
key <- function(ind) apply(ind, 1L, paste, collapse = "")
for (degree in 0:3) {
  ind <- if (degree == 0L) matrix(integer(), nrow = 1L) else indices[[degree]]
  for (j in 1:3) {
    step <- matrix(0, nrow(eta), ncol(eta))
    step[, j] <- h <- 1e-4
    d <- (derivative_at(eta - 2*step, degree) - 8*derivative_at(eta - step, degree) +
      8*derivative_at(eta + step, degree) - derivative_at(eta + 2*step, degree))/(12*h)
    target <- t(apply(cbind(ind, j), 1L, sort))
    cols <- match(key(target), key(indices[[degree + 1L]]))
    near(d, full[[paste0("l", degree + 1L)]][, cols, drop = FALSE], 5e-6)
  }
}

# Check complete moments independently by integrating the observed density.
params <- rbind(c(.24, 3.2, .4), c(.8, 8, .25), c(.53, 16, 1e-4), c(.25, 4, 0))
dg <- f$gratia_diagnostics(params, wt = 1, scale = 1, y = NULL, eta = NULL)
cut <- params[, 3L]/(1 + 2*params[, 3L])
a <- params[, 1L]*params[, 2L]
b <- (1 - params[, 1L])*params[, 2L]
p0 <- pbeta(cut, a, b)
p1 <- pbeta(cut, b, a)
near(dg$cdf(0), p0)
near(dg$cdf(1), rep(1, nrow(params)))
near(dg$cdf_left(0), rep(0, nrow(params)))
near(dg$cdf_left(1), 1 - p1)
stopifnot(identical(dg$cdf_left(1, log_p = TRUE, lower_tail = FALSE)[4L], -Inf))
near(dg$cdf_left(1, log_p = TRUE, lower_tail = FALSE)[1:3],
     pbeta(cut[1:3], b[1:3], a[1:3], log.p = TRUE))
for (i in seq_len(nrow(params))) {
  p <- params[i, , drop = FALSE]
  kappa <- p[1L, 3L]
  width <- 1 + 2*kappa
  density <- function(x) dbeta((x + kappa)/width, a[i], b[i])/width
  m <- p1[i] + integrate(function(x) x*density(x), 0, 1, rel.tol = 1e-10)$value
  v <- p0[i]*m^2 + p1[i]*(1 - m)^2 +
    integrate(function(x) (x - m)^2*density(x), 0, 1, rel.tol = 1e-10)$value
  near(dg$mean[i], m)
  near(dg$variance[i], v)
}
prob <- c(.005, .06, .4, .8)
reference_q <- pmin(1, pmax(0, (1 + 2*params[, 3L])*qbeta(prob, a, b) - params[, 3L]))
near(dg$qf(prob), reference_q)
near(dg$qf(log1p(-prob), log_p = TRUE, lower_tail = FALSE), reference_q)
near(f$qf(prob, params), reference_q)
rare <- f$gratia_diagnostics(cbind(.55, 170, 1e-10))
rare_cut <- 1e-10/(1 + 2e-10)
near(rare$cdf(0, log_p = TRUE), pbeta(rare_cut, 93.5, 76.5, log.p = TRUE))
near(rare$cdf_left(1, log_p = TRUE, lower_tail = FALSE),
     pbeta(rare_cut, 76.5, 93.5, log.p = TRUE))
rounded <- f$gratia_diagnostics(cbind(.05, 800, .25))
stopifnot(rounded$cdf(0) == 1, rounded$cdf_left(1) == 1,
          rounded$qf(1) == 1, rounded$qf(0, lower_tail = FALSE) == 1,
          rounded$qf(-Inf, log_p = TRUE) == 0, rounded$qf(0, log_p = TRUE) == 1)
mid <- c(.1, .55, .91, .3)
near(f$cdf(mid, params), pbeta((mid + params[, 3L])/(1 + 2*params[, 3L]), a, b))
near(dg$cdf_left(mid), dg$cdf(mid))
set.seed(47)
nsim <- 20000L
sim <- f$rd(params[rep(1L, nsim), , drop = FALSE])
stopifnot(all(sim >= 0 & sim <= 1))
near(c(mean(sim == 0), mean(sim == 1), mean(sim), var(sim)),
     c(p0[1L], p1[1L], dg$mean[1L], dg$variance[1L]), .008)

# Independently simulated responses and offsets in each predictor. A single
# free smoother makes the full REML score easy to reconstruct from its penalty.
set.seed(981)
n <- 300L
d <- data.frame(x = runif(n), z = runif(n), a = runif(n, -.13, .13),
                b = runif(n, -.1, .1), c = runif(n, -.08, .08))
d$y <- draw(cbind(1.5*sin(2*pi*d$x) + d$a, 1.2 + .6*d$z + d$b, -1.2 + .5*d$z + d$c))
d$w <- rep(c(0, .5, 2, 1, 1, 1), length.out = n)
form <- list(y ~ s(x, k = 6) + offset(a), ~ z + offset(b), ~ z + offset(c))
setup <- gam(form, family = f, data = d, weights = w, fit = FALSE)
stopifnot(length(setup$sp) == 1L, setup$sp < 0)
fit_method <- function(method, ...) {
  fit <- gam(form, family = f, data = d, weights = w, method = method, ...)
  stopifnot(identical(fit$method, method), identical(fit$outer.info$conv, "full convergence"),
            length(fit$sp) == 1L, fit$sp > 0, is.finite(fit$sp),
            all(is.finite(coef(fit))), is.finite(fit$gcv.ubre))
  eta <- predict(fit, type = "link", se.fit = TRUE)
  response <- predict(fit, type = "response", se.fit = TRUE)
  p <- parameters(eta$fit)
  stopifnot(identical(dim(response$fit), c(n, 8L)),
            identical(dim(response$fit), dim(response$se.fit)))
  near(fitted(fit), p)
  near(response$fit[, 1:3], p)
  delta <- cbind(p[, 1L]*(1 - p[, 1L]), p[, 2:3, drop = FALSE])
  near(response$se.fit[, 1:3], delta * eta$se.fit)
  near(response$fit[, 4L], f$cdf(0, p))
  distribution <- f$gratia_diagnostics(p, wt = d$w, scale = 1, y = d$y, eta = eta$fit)
  near(response$fit[, 6L], distribution$cdf_left(1, lower_tail = FALSE))
  near(rowSums(response$fit[, 4:6]), rep(1, n))
  near(response$fit[, 7L], distribution$mean)
  near(response$fit[, 8L], distribution$variance)
  near(as.numeric(logLik(fit)), sum(d$w*reference_ll(d$y, p)))
  fit
}
reml <- fit_method("REML")
X <- predict(reml, type = "lpmatrix")
response <- predict(reml, type = "response", se.fit = TRUE)
for (i in c(2L, 150L, 299L)) {
  eta_i <- reml$linear.predictors[i, , drop = FALSE]
  response_at <- function(eta) drop(f$predict(family = f, eta = eta)$fit)
  d_response <- vapply(1:3, function(j) {
    h <- matrix(0, 1L, 3L)
    h[j] <- 1e-4
    (response_at(eta_i + h) - response_at(eta_i - h))/(2*h[j])
  }, numeric(ncol(response$fit)))
  X_i <- matrix(0, 3L, ncol(X))
  for (j in 1:3) X_i[j, attr(X, "lpi")[[j]]] <- X[i, attr(X, "lpi")[[j]]]
  J <- d_response %*% X_i
  near(response$se.fit[i, ], sqrt(diag(J %*% reml$Vp %*% t(J))), 1e-6)
}
ll <- f$ll(d$y, X, coef(reml), d$w, f, reml$offset, deriv = 1L)
S <- matrix(0, ncol(X), ncol(X))
ix <- setup$off[1L] + seq_len(ncol(setup$S[[1L]])) - 1L
S[ix, ix] <- reml$sp[1L]*setup$S[[1L]]
rank <- setup$rank[1L]
log_det_S <- sum(log(eigen(S, symmetric = TRUE, only.values = TRUE)$values[seq_len(rank)]))
log_det_H <- 2*sum(log(diag(chol(S - ll$lbb))))
penalty <- drop(crossprod(coef(reml), S %*% coef(reml)))
reml_score <- -ll$l + (penalty + log_det_H - log_det_S - (ncol(X) - rank)*log(2*pi))/2
near(as.numeric(reml$gcv.ubre), reml_score)

# Actual NCV and QNCV scores on paired deletions with reordered predictions.
# Compare exact held-out likelihood to the prediction-scale quadratic variant.
idx <- c(seq(2, n, by = 2), seq(1, n, by = 2))
nei <- list(a = seq_len(n), ma = seq(2, n, by = 2), d = idx,
            md = seq(2, n, by = 2), jackknife = FALSE)
gamma <- 1.1
cv_sp <- cv_scores <- numeric(2L)
for (method in c("NCV", "QNCV")) {
  fit <- fit_method(method, nei = nei, gamma = gamma)
  stopifnot(identical(fit$family$qapprox, method == "QNCV"))
  eta <- fit$linear.predictors[idx, , drop = FALSE]
  held_out <- attr(fit$gcv.ubre, "eta.cv")
  stopifnot(identical(dim(held_out), dim(eta)), all(is.finite(held_out)))
  w <- d$w[idx]
  y <- d$y[idx]
  train_ll <- sum(w * reference_ll(y, parameters(eta)))
  if (method == "NCV") {
    held_ll <- sum(w * reference_ll(y, parameters(held_out)))
    expected <- -train_ll - gamma*(held_ll - train_ll)
  } else {
    j <- jet(y, eta, w, order = 2L)
    shift <- held_out - eta
    h_shift <- vapply(1:3, function(k) rowSums(j$l2[, f$tri$i2[k, ]] * shift), numeric(n))
    expected <- -train_ll - gamma*sum(shift * (j$l1 + h_shift/2))
  }
  near(as.numeric(fit$gcv.ubre), expected)
  i <- if (method == "NCV") 1L else 2L
  cv_sp[i] <- fit$sp
  cv_scores[i] <- fit$gcv.ubre
}
stopifnot(all(abs(log(cv_sp/reml$sp)) > .01), abs(diff(cv_scores)) > .0001)

# Fit the full three-parameter model when two zeros and one one carry all
# endpoint information. Simulating independently makes the atom count explicit.
set.seed(56)
x <- runif(250)
ys <- draw(cbind(.95*sin(2*pi*x), rep(log(3.7), length(x)), rep(log(.018), length(x))))
stopifnot(sum(ys == 0) == 2L, sum(ys == 1) == 1L)
sparse <- gam(list(ys ~ s(x, k = 5), ~ 1, ~ 1), family = f, method = "REML")
stopifnot(identical(sparse$outer.info$conv, "full convergence"), all(is.finite(coef(sparse))),
          all(is.finite(fitted(sparse))), all(fitted(sparse)[, 3L] > 0))

dg <- f$gratia_diagnostics(fitted(reml), d$w, 1, d$y, reml$linear.predictors)
near(residuals(reml, type = "response"), d$y - dg$mean)
near(residuals(reml, type = "pearson"), sqrt(d$w)*(d$y - dg$mean)/sqrt(dg$variance))

# The full distribution hook is supported by recent versions of gratia.
if (requireNamespace("gratia", quietly = TRUE) &&
    exists("response_distribution", envir = asNamespace("gratia"), inherits = FALSE)) {
  adapter <- getFromNamespace("response_distribution", "gratia")(reml)
  near(adapter$mean, dg$mean)
  near(adapter$variance, dg$variance)
  lo <- dg$cdf_left(d$y)
  hi <- dg$cdf(d$y)
  pit <- gratia::quantile_residuals(reml, type = "pit", seed = 22)
  qr <- gratia::quantile_residuals(reml, type = "quantile", seed = 22)
  atoms <- d$y == 0 | d$y == 1
  stopifnot(all(is.finite(qr)), all(pit[atoms] > lo[atoms] & pit[atoms] < hi[atoms]))
  near(pit[!atoms], hi[!atoms])
  near(qnorm(pit), qr)
  prediction <- gratia::dharma_residuals(reml, n = 20L, seed = 23)
  stopifnot(length(prediction) == n, all(prediction >= 0 & prediction <= 1))
  app <- gratia::appraise(reml, seed = 24)
  simulated <- gratia::appraise(reml, method = "simulate", type = "pearson",
    use_worm = TRUE, n_simulate = 8L, ppcheck = TRUE, n_ppc = 5L, seed = 25)
  render <- function(...) {
    file <- tempfile(fileext = ".pdf")
    grDevices::pdf(file)
    on.exit({ grDevices::dev.off(); unlink(file) })
    for (plot in list(...)) print(plot)
  }
  render(app, simulated)
}
