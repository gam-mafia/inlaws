library("inlaws")

near <- function(actual, expected, tol = 1e-6) {
  stopifnot(identical(dim(actual), dim(expected)),
    all(is.finite(actual)), all(is.finite(expected)),
    max(abs(actual - expected) / pmax(1, abs(expected))) < tol)
}

fails <- function(expr, pattern) {
  error <- tryCatch(force(expr), error = identity)
  stopifnot(inherits(error, "error"), grepl(pattern, conditionMessage(error)))
}

# Stan's full-density formula using the scale matrix and a dense solve.
log_density <- function(y, eta, min.df = 3) {
  D <- ncol(y)
  location <- seq_len(D)
  log_scale <- D + location
  vapply(seq_len(nrow(y)), function(i) {
    raw <- diag(D)
    raw_t <- t(raw)
    raw_t[upper.tri(raw_t)] <- eta[i, (2L * D + 2L):ncol(eta)]
    raw <- t(raw_t)
    L <- raw * (exp(eta[i, log_scale]) / sqrt(rowSums(raw^2)))
    scale <- tcrossprod(L)
    v <- y[i, ] - eta[i, location]
    delta <- sum(v * solve(scale, v))
    nu <- min.df + exp(eta[i, 2L * D + 1L])
    lgamma((nu + D) / 2) - lgamma(nu / 2) -
      (D * log(nu * pi) + as.numeric(determinant(scale)$modulus)) / 2 -
      (nu + D) / 2 * log1p(delta / nu)
  }, numeric(1L))
}

# Check all packed derivatives, including correlations in the same row of
# the Cholesky factor and df below both finite-moment thresholds.
derivatives <- getFromNamespace(".mvt_derivatives", "inlaws")
set.seed(640)
for (D in 2:3) {
  q <- 2L * D + 1L + choose(D, 2L)
  y <- matrix(runif(3L * D, -.8, .8), 3L)
  eta <- matrix(runif(3L * q, -.6, .6), 3L)
  eta[, 2L * D + 1L] <- log(c(.7, 1.7, 12))
  wt <- c(.7, 2, 0)
  tri <- mvt(D, min.df = 0)$tri
  evaluate <- function(eta, order) derivatives(y, eta, wt, tri, 0, order)
  d <- evaluate(eta, 3L)
  reference <- function(eta) wt * log_density(y, eta, min.df = 0)
  near(d$l0, reference(eta), 1e-11)
  near(d$l, sum(reference(eta)), 1e-11)
  stopifnot(all(d$l1[3L, ] == 0), all(d$l2[3L, ] == 0), all(d$l3[3L, ] == 0))
  h <- 1e-5
  for (j in seq_len(q)) {
    plus <- minus <- eta
    plus[, j] <- plus[, j] + h
    minus[, j] <- minus[, j] - h
    a <- evaluate(plus, 2L)
    b <- evaluate(minus, 2L)
    near(d$l1[, j], (reference(plus) - reference(minus)) / (2 * h))
    near(d$l2[, tri$i2[j, ], drop = FALSE], (a$l1 - b$l1) / (2 * h))
    for (k in seq_len(q)) {
      columns <- tri$i2[k, ]
      near(d$l3[, tri$i3[j, k, ], drop = FALSE],
        (a$l2[, columns, drop = FALSE] - b$l2[, columns, drop = FALSE]) / (2 * h))
    }
  }
}

# Generate independently of the family, with offsets in all types of
# predictor except correlation and a shared inverse chi-squared multiplier.
set.seed(5120)
n <- 180L
dat <- data.frame(x = runif(n), s1 = rnorm(n, sd = .05),
  s2 = rnorm(n, sd = .05), os = rnorm(n, sd = .04), od = rnorm(n, sd = .1),
  w = rep(c(.75, 1, 1.25), length.out = n))
dat$w[5L] <- 0
location <- with(dat, cbind(1.4 * sin(2 * pi * x) + s1,
                           1.2 * cos(2 * pi * x) + s2))
scales <- with(dat, cbind(exp(-.75 + .4 * x + os), .52))
nu <- 3 + exp(.5 + dat$od)
rho <- .5
noise <- matrix(rnorm(2L * n), n) %*% chol(matrix(c(1, rho, rho, 1), 2L))
dat$y <- location + scales * noise / sqrt(rchisq(n, nu) / nu)
colnames(dat$y) <- c("a", "b")
fam <- mvt()
form <- list(y ~ s(x, k = 6) + offset(s1), ~ s(x, k = 6) + offset(s2),
  ~ x + offset(os), ~ 1, ~ 1 + offset(od), ~ 1)

# Each method optimizes freely estimated smoothing parameters in gam().
fits <- setNames(lapply(c("REML", "NCV", "QNCV"), function(method) {
  fit <- gam(form, data = dat, weights = w, family = mvt(), method = method)
  stopifnot(identical(fit$method, method), length(fit$sp) == 2L,
    all(is.finite(fit$sp) & fit$sp > 0), all(is.finite(vcov(fit))),
    is.finite(fit$gcv.ubre), fit$outer.info$conv == "full convergence")
  if (method != "REML")
    stopifnot(identical(fit$family$qapprox, method == "QNCV"), is.finite(fit$NCV))
  fit
}), c("REML", "NCV", "QNCV"))
fit <- fits$REML
lp <- predict(fit, type = "link")
prediction <- predict(fit, type = "response", se.fit = TRUE)
stopifnot(identical(dim(lp), c(n, 6L)),
  identical(dim(prediction$se.fit), c(n, 2L)), all(prediction$se.fit > 0),
  sqrt(mean((prediction$fit - location)^2)) < .25)
near(fitted(fit), lp, 1e-10)
near(prediction$fit, lp[, 1:2, drop = FALSE], 1e-10)
near(predict(fit, newdata = dat[1:4, ], type = "response"),
  prediction$fit[1:4, , drop = FALSE], 1e-10)
near(as.numeric(logLik(fit)), sum(dat$w * log_density(dat$y, lp)), 1e-10)
correlation <- fit$family$data$correlation
stopifnot(identical(colnames(correlation), colnames(dat$y)))
theta <- lp[1L, 6L]
near(correlation, matrix(c(1, theta / sqrt(1 + theta^2),
  theta / sqrt(1 + theta^2), 1), 2L), 1e-12)

# Grouped deletions have unequal, reordered, and repeated held-out rows.
# Check smoothing derivatives at fixed log smoothing parameters as well as
# both NCV criteria against explicitly assembled deletion solves.
nei <- list(a = c(4, 5, 6, 11, 12, 13, 4, 5, 6, 19, 20, 21),
  ma = c(3, 6, 9, 12), d = c(5, 6, 13, 12, 6, 20),
  md = c(2, 4, 5, 6), jackknife = FALSE)
G <- gam(form, data = dat, weights = w, family = fam, fit = FALSE)
Sl <- mgcv:::Sl.setup(G)
X <- mgcv:::Sl.initial.repara(Sl, G$X, both.sides = FALSE)
gamma <- 1.2
control <- gam.control(epsilon = 1e-11)
start <- NULL
fit_at <- function(log_sp, method, deriv = 1L) {
  family <- fam
  family$qapprox <- method == "QNCV"
  score <- if (method == "REML") "REML" else "NCV"
  mgcv:::gam.fit5(X, G$y, log_sp, Sl, weights = G$w, offset = G$offset,
    deriv = deriv, family = family, scoreType = score, control = control,
    start = start, gamma = gamma, nei = nei)
}

direction <- c(.6, -.8)
log_sp <- log(fit$sp) + .35 * direction
step <- 1e-3
base <- fit_at(log_sp, "REML")
start <- base$coefficients
for (method in names(fits)) {
  value <- fit_at(log_sp, method)
  score <- if (method == "REML") "REML" else "NCV"
  a <- fit_at(log_sp + step * direction, method)[[score]]
  b <- fit_at(log_sp - step * direction, method)[[score]]
  near(sum(direction * value[[paste0(score, "1")]]), as.numeric(a - b) / (2 * step),
    1e-5)
  if (method == "REML") next

  lp <- value$linear.predictors
  d <- derivatives(G$y, lp, G$w, fam$tri, 3, 2L)
  design <- lapply(seq_len(n), function(i) {
    Z <- matrix(0, fam$nlp, ncol(X))
    jj <- attr(X, "lpi")
    for (j in seq_along(jj)) Z[j, jj[[j]]] <- X[i, jj[[j]]]
    Z
  })
  hessian <- lapply(seq_len(n), function(i)
    matrix(d$l2[i, fam$tri$i2], fam$nlp))
  beta_score <- Map(function(Z, i) drop(crossprod(Z, d$l1[i, ])),
    design, seq_len(n))
  beta_hessian <- Map(function(Z, h) crossprod(Z, h %*% Z), design, hessian)
  H <- base$St - Reduce(`+`, beta_hessian)
  held_eta <- lp[nei$d, , drop = FALSE]
  for (i in seq_along(nei$ma)) {
    omitted <- nei$a[(c(0L, nei$ma)[i] + 1L):nei$ma[i]]
    held <- (c(0L, nei$md)[i] + 1L):nei$md[i]
    delta <- solve(H + Reduce(`+`, beta_hessian[omitted]), Reduce(`+`, beta_score[omitted]))
    for (j in held) held_eta[j, ] <- held_eta[j, ] - drop(design[[nei$d[j]]] %*% delta)
  }
  near(attr(value$NCV, "eta.cv"), held_eta, 1e-7)
  full <- log_density(G$y[nei$d, , drop = FALSE], lp[nei$d, , drop = FALSE])
  if (method == "NCV") {
    held <- log_density(G$y[nei$d, , drop = FALSE], held_eta)
    expected <- -sum(G$w[nei$d] * (gamma * held + (1 - gamma) * full))
  } else {
    changes <- held_eta - lp[nei$d, , drop = FALSE]
    correction <- vapply(seq_along(nei$d), function(i) {
      row <- nei$d[i]
      v <- changes[i, ]
      sum(v * (d$l1[row, ] + drop(hessian[[row]] %*% v) / 2))
    }, numeric(1L))
    expected <- -sum(G$w[nei$d] * full + gamma * correction)
  }
  near(as.numeric(value$NCV), expected, 1e-7)
}

fails(gam(form, data = dat, family = mvt(3)), "formula|predictor|column")
varying_correlation <- form
varying_correlation[[6L]] <- ~ x
fails(gam(varying_correlation, data = dat, family = mvt()), "correlation")

# Marginal moments and probabilities follow the univariate Student-t.
lp <- predict(fit, type = "link")
diagnostics <- fit$family$gratia_diagnostics(lp, fit$prior.weights, 1, fit$y, lp)
mu <- prediction$fit
sigma <- exp(lp[, 3:4, drop = FALSE])
nu <- 3 + exp(lp[, 5L])
variance <- sigma^2 * (nu / (nu - 2))
pit <- pt((fit$y - mu) / sigma, nu)
pearson <- (fit$y - mu) / sqrt(variance) * sqrt(fit$prior.weights)
stopifnot(diagnostics$mean_available, diagnostics$variance_available,
  !diagnostics$independent, diagnostics$joint_available)
near(diagnostics$mean, mu, 1e-12)
near(diagnostics$variance, variance, 1e-12)
near(diagnostics$cdf(fit$y), pit, 1e-12)
near(diagnostics$log_lik(fit$y), fit$prior.weights * log_density(fit$y, lp), 1e-10)
near(diagnostics$qf(diagnostics$cdf(fit$y, log_p = TRUE, lower_tail = FALSE),
  log_p = TRUE, lower_tail = FALSE), fit$y, 1e-9)
near(residuals(fit, type = "response"), fit$y - mu, 1e-12)
near(residuals(fit, type = "pearson"), pearson, 1e-12)
near(diagnostics$diagnostic_residuals(fit$y, "pearson"), pearson, 1e-12)
stopifnot(identical(dim(diagnostics$rd()), c(n, 2L)))

incomplete <- dat
incomplete$y[3L, 2L] <- NA_real_
excluded_fit <- gam(form, data = incomplete, weights = w, family = mvt(),
  method = "REML", na.action = na.exclude)
set.seed(35)
padded_draw <- excluded_fit$family$rd(fitted(excluded_fit))
set.seed(35)
observed_draw <- excluded_fit$family$rd(excluded_fit$fitted.values)
stopifnot(identical(dim(padded_draw), c(n, 2L)), all(is.na(padded_draw[3L, ])))
near(padded_draw[-3L, , drop = FALSE], observed_draw, 1e-12)

no_moments <- mvt(min.df = 0)
lp_heavy <- lp[1:3, , drop = FALSE]
lp_heavy[, 5L] <- log(c(.7, 1.5, 2.5))
diag_heavy <- no_moments$gratia_diagnostics(lp_heavy, c(1, 1, 1), 1,
  fit$y[1:3, , drop = FALSE], lp_heavy)
stopifnot(!diag_heavy$mean_available, !diag_heavy$variance_available,
  all(is.na(diag_heavy$mean[1L, ])), all(is.finite(diag_heavy$mean[-1L, ])),
  all(is.na(diag_heavy$variance[1L, ])), all(is.infinite(diag_heavy$variance[2L, ])),
  all(is.finite(diag_heavy$variance[3L, ])), all(is.finite(diag_heavy$cdf(0))))
stopifnot(all(is.na(diag_heavy$diagnostic_residuals(fit$y[1:3, ], "response")[1L, ])),
  all(is.na(diag_heavy$diagnostic_residuals(fit$y[1:3, ], "pearson")[1:2, ])))

# Zero scale correlation still leaves joint tails dependent through the
# common Student-t multiplier.
set.seed(721)
sim_eta <- matrix(rep(c(0, 0, 0, 0, log(.5), 0), each = 10000L), 10000L)
draw <- fam$rd(sim_eta, NULL, 1)
extreme <- abs(draw) > 1.5
stopifnot(mean(extreme[, 1L] & extreme[, 2L]) > 1.2 * prod(colMeans(extreme)))

if (requireNamespace("gratia", quietly = TRUE)) {
  # Older gratia releases do not use the native diagnostic protocol.
  from_family <- get0("extend_family_distribution", envir = asNamespace("gratia"))
  if (is.function(from_family) &&
      any(grepl("gratia_diagnostics", deparse(body(from_family)), fixed = TRUE))) {
    near(gratia::quantile_residuals(fit, type = "pit"), pit, 1e-12)
    near(gratia::quantile_residuals(fit, type = "quantile"), qnorm(pit), 1e-10)
    appraisal <- gratia::appraise(fit, n_simulate = 5, seed = 91)
    qq <- gratia::qq_plot(fit, method = "simulate", type = "pearson",
      n_simulate = 5, seed = 91)
    worm <- gratia::worm_plot(fit, method = "simulate", type = "response",
      n_simulate = 5, seed = 91)
    stopifnot(inherits(appraisal, "patchwork"), inherits(qq, "ggplot"),
      inherits(worm, "ggplot"))
  }
}

# Estimate the degrees-of-freedom contrast as a coefficient, independently
# of the simultaneous log-scale contrast.
set.seed(189)
n_tail <- 650L
tail_data <- data.frame(x = runif(n_tail, -1, 1),
  z = rep(0:1, length.out = n_tail))
tail_df <- 3.1 + 5.9 * tail_data$z
tail_noise <- matrix(rnorm(2L * n_tail), n_tail) %*%
  chol(matrix(c(1, .4, .4, 1), 2L))
tail_location <- with(tail_data, cbind(x, -.5 * x))
tail_scale <- with(tail_data, cbind(exp(.3 * x), rep(.8, n_tail)))
tail_data$y <- tail_location + tail_scale * tail_noise /
  sqrt(rchisq(n_tail, tail_df) / tail_df)
tail_fit <- gam(list(y ~ x, ~ x, ~ x, ~ 1, ~ z, ~ 1), data = tail_data,
  family = mvt(min.df = 2), method = "REML")
tail_lp <- predict(tail_fit, type = "link")
estimated_df <- 2 + exp(tail_lp[1:2, 5L])
stopifnot(all(is.finite(estimated_df)), diff(estimated_df) > 1)
near(as.numeric(logLik(tail_fit)), sum(log_density(tail_data$y, tail_lp, 2)), 1e-10)
