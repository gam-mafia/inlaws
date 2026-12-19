source("helpers-mvt.R", local = TRUE)

# The six predictors describe a bivariate response, so response
# predictions return only the two locations and their standard errors.
fit <- fit_mvt("REML")

# Supplying the neighbourhood only when reusing the setup bypasses presetup.
G <- gam(form, data = dat, weights = w, family = mvt(), fit = FALSE)
i <- seq_len(n)
paired <- list(a = as.vector(rbind(i, c(i[-1L], 1L))), ma = 2L * i,
               d = i, md = i, jackknife = TRUE)
expect_error(gam(G = G, method = "NCV", nei = paired), "jackknife = FALSE")
lp <- predict(fit, type = "link")
prediction <- predict(fit, type = "response", se.fit = TRUE)
expect_identical(dim(lp), c(n, 6L))
expect_identical(dim(prediction$se.fit), c(n, 2L))
expect_true(all(prediction$se.fit > 0))
expect_true(sqrt(mean((prediction$fit - location)^2)) < 0.25)
expect_close(fitted(fit), lp, 1e-10)
expect_close(prediction$fit, lp[, 1:2, drop = FALSE], 1e-10)
expect_close(
  predict(fit, newdata = dat[1:4, ], type = "response"),
  prediction$fit[1:4, , drop = FALSE],
  1e-10
)
expect_close(
  as.numeric(logLik(fit)),
  sum(dat$w * log_density(dat$y, lp)),
  1e-10
)
correlation <- fit$family$data$correlation
expect_identical(colnames(correlation), colnames(dat$y))
theta <- lp[1L, 6L]
expect_close(
  correlation,
  matrix(c(1, theta / sqrt(1 + theta^2), theta / sqrt(1 + theta^2), 1), 2L),
  1e-12
)

# Reject a mismatch in response dimension and covariate-dependent correlation.
expect_error(gam(form, data = dat, family = mvt(3)), "formula|predictor|column")
varying_correlation <- form
varying_correlation[[6L]] <- ~x
expect_error(
  gam(varying_correlation, data = dat, family = mvt()),
  "correlation"
)

# Marginal moments and probabilities follow the univariate Student-t.
lp <- predict(fit, type = "link")
diagnostics <- fit$family$gratia_diagnostics(
  lp,
  fit$prior.weights,
  1,
  fit$y,
  lp
)
mu <- prediction$fit
sigma <- exp(lp[, 3:4, drop = FALSE])
nu <- 3 + exp(lp[, 5L])
variance <- sigma^2 * (nu / (nu - 2))
pit <- pt((fit$y - mu) / sigma, nu)
pearson <- (fit$y - mu) / sqrt(variance) * sqrt(fit$prior.weights)
expect_true(diagnostics$mean_available)
expect_true(diagnostics$variance_available)
expect_true(!diagnostics$independent)
expect_true(diagnostics$joint_available)
expect_close(diagnostics$mean, mu, 1e-12)
expect_close(diagnostics$variance, variance, 1e-12)
expect_close(diagnostics$cdf(fit$y), pit, 1e-12)
expect_close(
  diagnostics$log_lik(fit$y),
  fit$prior.weights * log_density(fit$y, lp),
  1e-10
)
expect_close(
  diagnostics$qf(
    diagnostics$cdf(fit$y, log_p = TRUE, lower_tail = FALSE),
    log_p = TRUE,
    lower_tail = FALSE
  ),
  fit$y,
  1e-9
)
expect_close(residuals(fit, type = "response"), fit$y - mu, 1e-12)
expect_close(residuals(fit, type = "pearson"), pearson, 1e-12)
expect_close(diagnostics$diagnostic_residuals(fit$y, "pearson"), pearson, 1e-12)
expect_identical(dim(diagnostics$rd()), c(n, 2L))

# If one component is missing, na.exclude should restore that row in
# simulated responses without changing the draws for other rows.
incomplete <- dat
incomplete$y[3L, 2L] <- NA_real_
excluded_fit <- gam(
  form,
  data = incomplete,
  weights = w,
  family = mvt(),
  method = "REML",
  na.action = na.exclude
)
set.seed(35)
padded_draw <- excluded_fit$family$rd(fitted(excluded_fit))
set.seed(35)
observed_draw <- excluded_fit$family$rd(excluded_fit$fitted.values)
expect_identical(dim(padded_draw), c(n, 2L))
expect_true(all(is.na(padded_draw[3L, ])))
expect_close(padded_draw[-3L, , drop = FALSE], observed_draw, 1e-12)

# Vary degrees of freedom across both moment thresholds. A missing
# mean or variance must not prevent calculation of probabilities.
no_moments <- mvt(min.df = 0)
lp_heavy <- lp[1:3, , drop = FALSE]
lp_heavy[, 5L] <- log(c(0.7, 1.5, 2.5))
diag_heavy <- no_moments$gratia_diagnostics(
  lp_heavy,
  c(1, 1, 1),
  1,
  fit$y[1:3, , drop = FALSE],
  lp_heavy
)
expect_true(!diag_heavy$mean_available)
expect_true(!diag_heavy$variance_available)
expect_true(all(is.na(diag_heavy$mean[1L, ])))
expect_true(all(is.finite(diag_heavy$mean[-1L, ])))
expect_true(all(is.na(diag_heavy$variance[1L, ])))
expect_true(all(is.infinite(diag_heavy$variance[2L, ])))
expect_true(all(is.finite(diag_heavy$variance[3L, ])))
expect_true(all(is.finite(diag_heavy$cdf(0))))
expect_true(all(is.na(diag_heavy$diagnostic_residuals(fit$y[1:3, ], "response")[
  1L,
])))
expect_true(all(is.na(diag_heavy$diagnostic_residuals(fit$y[1:3, ], "pearson")[
  1:2,
])))

# Zero scale correlation still leaves joint tails dependent through the
# common Student-t multiplier.
set.seed(721)
sim_eta <- matrix(rep(c(0, 0, 0, 0, log(0.5), 0), each = 10000L), 10000L)
draw <- fam$rd(sim_eta, NULL, 1)
extreme <- abs(draw) > 1.5
expect_true(mean(extreme[, 1L] & extreme[, 2L]) > 1.2 * prod(colMeans(extreme)))

if (requireNamespace("gratia", quietly = TRUE)) {
  # Older gratia releases do not use the native diagnostic protocol.
  from_family <- get0(
    "extend_family_distribution",
    envir = asNamespace("gratia")
  )
  if (
    is.function(from_family) &&
      any(grepl("gratia_diagnostics", deparse(body(from_family)), fixed = TRUE))
  ) {
    expect_close(gratia::quantile_residuals(fit, type = "pit"), pit, 1e-12)
    expect_close(
      gratia::quantile_residuals(fit, type = "quantile"),
      qnorm(pit),
      1e-10
    )
    appraisal <- gratia::appraise(fit, n_simulate = 5, seed = 91)
    qq <- gratia::qq_plot(
      fit,
      method = "simulate",
      type = "pearson",
      n_simulate = 5,
      seed = 91
    )
    worm <- gratia::worm_plot(
      fit,
      method = "simulate",
      type = "response",
      n_simulate = 5,
      seed = 91
    )
    expect_inherits(appraisal, "patchwork")
    expect_inherits(qq, "ggplot")
    expect_inherits(worm, "ggplot")
  }
}
