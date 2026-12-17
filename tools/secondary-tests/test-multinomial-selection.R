source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-multinomial.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Compare the REML optimum for two independent smooths across Newton,
# BFGS and EFS. Verify that EFS includes the offsets in the likelihood.
reml <- gam(
  form,
  family = multinomial(2),
  data = dat,
  weights = w,
  method = "REML"
)
reml_bfgs <- gam(
  form,
  family = multinomial(2),
  data = dat,
  weights = w,
  method = "REML",
  optimizer = c("outer", "bfgs")
)
reml_efs <- gam(
  form,
  family = multinomial(2),
  data = dat,
  weights = w,
  method = "REML",
  optimizer = "efs"
)
fits <- list(Newton = reml, BFGS = reml_bfgs, EFS = reml_efs)
for (optimiser in names(fits)) {
  fit <- fits[[optimiser]]
  expect_true(fit$method == "REML", info = optimiser)
  expect_true(fit$outer.info$conv == "full convergence", info = optimiser)
  expect_length(fit$sp, 2L, info = optimiser)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0), info = optimiser)
  expect_true(all(is.finite(vcov(fit))), info = optimiser)
}
expect_numeric_equal(reml$gcv.ubre, reml_bfgs$gcv.ubre, tolerance = 1e-7)
expect_numeric_equal(coef(reml), coef(reml_bfgs), tolerance = 5e-4)
expect_numeric_equal(reml$gcv.ubre, reml_efs$gcv.ubre, tolerance = 1e-5)
expect_numeric_equal(
  reml_efs$linear.predictors,
  predict(reml_efs, type = "link"),
  tolerance = 1e-7
)
expect_numeric_equal(
  logLik(reml_efs),
  sum(dat$w * log_mass(dat$y, predict(reml_efs, type = "response"))),
  tolerance = 1e-7
)

# Optimise both smoothing parameters by cross-validation, then check
# the criterion at the selected optimum against the independent calculation.
for (method in c("NCV", "QNCV")) {
  fit <- gam(
    form,
    family = multinomial(2),
    data = dat,
    weights = w,
    method = method,
    nei = nei,
    gamma = gamma
  )
  expect_true(fit$method == method, info = method)
  expect_true(fit$outer.info$conv == "full convergence", info = method)
  expect_identical(fit$family$qapprox, method == "QNCV", info = method)
  expect_length(fit$sp, 2L, info = method)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0), info = method)
  expect_true(is.finite(fit$gcv.ubre), info = method)
  expect_true(is.finite(fit$NCV), info = method)
  expect_cv_score(fit, method)
}

# Both single-predictor formula styles can select smoothing parameters by NCV.
smooth2 <- y2 ~ s(x, k = 6) + offset(o)
for (method in c("NCV", "QNCV")) {
  fit2 <- gam(smooth2, family = multinomial(), data = dat, method = method)
  list_fit <- gam(
    list(smooth2),
    family = multinomial(),
    data = dat,
    method = method
  )
  for (fit in list(fit2, list_fit)) {
    expect_true(fit$method == method, info = method)
    expect_true(fit$outer.info$conv == "full convergence", info = method)
    expect_length(fit$sp, 1L, info = method)
    expect_true(is.finite(fit$sp) && fit$sp > 0, info = method)
    expect_true(is.finite(fit$NCV), info = method)
    expect_true(all(is.finite(vcov(fit))), info = method)
  }
  expect_numeric_equal(fit2$sp, list_fit$sp, tolerance = 1e-7, info = method)
  expect_numeric_equal(fit2$NCV, list_fit$NCV, tolerance = 1e-7, info = method)
  expect_numeric_equal(
    predict(fit2, type = "response"),
    predict(list_fit, type = "response"),
    tolerance = 1e-7,
    info = method
  )
}

family <- multinomial(2)
# Native gratia integration uses the count margins and jointly simulated
# reference draws. Render both the default and quantile appraisals.
if (
  requireNamespace("gratia", quietly = TRUE) &&
    exists(
      "extend_family_distribution",
      asNamespace("gratia"),
      inherits = FALSE
    )
) {
  set.seed(846)
  dat <- data.frame(x = runif(140L))
  e <- with(dat, cbind(sin(2 * pi * x), 2 * x - 1))
  y <- cbind(sample(1:5, nrow(dat), replace = TRUE), 1, 3)
  dat$y <- family$gratia_diagnostics(e, 1, 1, y, e)$rd()
  dat$x[5L] <- NA_real_
  dat$y[11L, 3L] <- NA_real_
  keep <- complete.cases(dat)
  fit <- mgcv::gam(
    list(y ~ s(x, k = 6), ~x),
    family = family,
    data = dat,
    method = "REML",
    na.action = na.exclude
  )
  d <- fit$family$gratia_diagnostics(
    fitted(fit),
    fit$prior.weights,
    1,
    fit$y,
    fit$linear.predictors
  )
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 631)
  qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 631)
  expect_identical(dim(pit), dim(dat$y))
  expect_true(all(is.na(pit[!keep, ])))
  expect_true(all(pit[keep, ] > d$cdf_left(fit$y)))
  expect_true(all(pit[keep, ] < d$cdf(fit$y)))
  expect_equal(
    qr[keep, ],
    qnorm(pit[keep, ]),
    tolerance = 1e-8,
    check.attributes = FALSE
  )

  default <- suppressMessages(gratia::appraise(fit, n_simulate = 5, seed = 631))
  quantile <- gratia::appraise(
    fit,
    type = "quantile",
    n_simulate = 5,
    seed = 631
  )
  expect_inherits(default, "patchwork")
  expect_inherits(quantile, "patchwork")
  render <- function(file) {
    grDevices::pdf(file)
    on.exit(grDevices::dev.off())
    print(default)
    print(quantile)
  }
  file <- tempfile(fileext = ".pdf")
  render(file)
  expect_true(file.size(file) > 0L)
  unlink(file)
}
