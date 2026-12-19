source("helpers-von-mises.R", local = TRUE)

# Reconstruct the REML criterion for two smooths and check the same
# fit with the angular period expressed explicitly in radians or degrees.
reml <- fit_angles("REML")
check_degrees("REML", reml)

# A precomputed setup must enforce the same optimizer policy.
G <- gam(form, data = d, family = von_mises(), fit = FALSE)
expect_error(gam(G = G, method = "REML", optimizer = "efs"), "Newton or BFGS")
expect_close(coef(gam(G = G, method = "REML")), coef(reml), 1e-6)

explicit_radians <- gam(
  form,
  data = d,
  family = von_mises(period = 2 * pi),
  method = "REML"
)
expect_close(explicit_radians$y, reml$y)
expect_close(fitted(explicit_radians), fitted(reml))
for (invalid in list(
  0,
  -24,
  Inf,
  NA_real_,
  NaN,
  "360",
  numeric(0),
  c(24, 360),
  TRUE
)) {
  expect_error(
    von_mises(period = invalid),
    "period",
    fixed = TRUE,
    info = paste("period", paste(invalid, collapse = ", "))
  )
}

# Without smooths, use both predictors to test scoring without
# jackknife covariance or smoothing parameter optimisation.
for (method in c("NCV", "QNCV")) {
  linear <- list(y ~ x, ~z)
  fit <- gam(
    linear,
    data = d,
    family = f,
    method = method,
    nei = list(jackknife = FALSE)
  )
  expect_close(as.numeric(fit$gcv.ubre), cv_score(fit), info = method)
}

# The identity predictor can cross the seam without a jump in likelihood or
# residuals. Observations equivalent modulo 2*pi share the diagnostic branch.
d$y <- draw_angles(pi + 1.4 * (d$x - 0.5), 9)
d$y <- d$y + rep(c(-2 * pi, 0, 2 * pi), length.out = n)
clock <- d
clock$y <- d$y * 12 / pi
links <- c("identity", "log")
reference <- gam(list(y ~ x, ~1), data = d, family = von_mises(links))
fit <- gam(
  list(y ~ x, ~1),
  data = clock,
  family = von_mises(links, period = 24)
)
pars <- fitted(fit)
lp <- predict(fit, type = "link")
expect_close(coef(fit), coef(reference))
expect_close(pars, fitted(reference))
expect_true(diff(range(pars[, 1L])) > 5)
expect_true(abs(diff(range(lp[, 1L]))) < 2)
expect_true(all(fit$y >= -pi & fit$y < pi))
expect_close(fit$y, wrap(d$y))
expect_close(pars[, 1L], wrap(lp[, 1L]))
delta <- wrap(d$y - pars[, 1L])
expect_close(residuals(fit, type = "response"), delta)
expect_close(
  residuals(fit, type = "deviance"),
  2 * sqrt(pars[, 2L]) * sin(delta / 2)
)

if (
  requireNamespace("gratia", quietly = TRUE) &&
    exists(
      "extend_family_distribution",
      envir = asNamespace("gratia"),
      inherits = FALSE
    )
) {
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 91)
  qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 91)
  expect_close(pit, f$cdf(fit$y, pars))
  expect_close(qr, qnorm(pit))
  p_sim <- gratia::dharma_residuals(fit, n = 100L, seed = 92)
  expect_length(p_sim, n)
  expect_true(all(p_sim >= 0 & p_sim <= 1))
  expect_true(sqrt(mean((p_sim - pit)^2)) < 0.08)

  appraisal <- gratia::appraise(
    fit,
    method = "simulate",
    type = "deviance",
    n_simulate = 5L,
    seed = 93
  )
  worm <- gratia::worm_plot(
    fit,
    method = "simulate",
    type = "pearson",
    n_simulate = 5L,
    seed = 94
  )
  expect_inherits(appraisal, "patchwork")
  expect_inherits(worm, "ggplot")
  grDevices::pdf(file = NULL)
  tryCatch(
    {
      print(appraisal)
      print(worm)
    },
    finally = grDevices::dev.off()
  )
}
