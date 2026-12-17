source(
  system.file(
    "tinytest",
    "helpers-compositions.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-logistic-normal.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Refit with and without correlation shrinkage for each criterion.
# Use grouped deletions throughout and also leave one row out when
# the correlation is unpenalised.
for (lkj in c(1, 30)) {
  prior <- paste("LKJ shape", lkj)
  for (method in c("NCV", "QNCV")) {
    cv_fit <- gam(
      form,
      data = dat,
      family = logistic_normal(3L, 2L, lkj = lkj),
      method = method,
      nei = nei,
      gamma = 1.3
    )
    expect_identical(cv_fit$method, method, info = paste(method, prior))
    expect_true(is.finite(cv_fit$gcv.ubre), info = paste(method, prior))
    expect_length(cv_fit$sp, 2L, info = paste(method, prior))
    expect_true(all(is.finite(coef(cv_fit))), info = paste(method, prior))
    if (lkj == 1) {
      loo_fit <- gam(
        form,
        data = dat,
        family = logistic_normal(3L, 2L),
        method = method
      )
      expect_identical(loo_fit$method, method, info = paste(method, prior))
      expect_true(is.finite(loo_fit$NCV), info = paste(method, prior))
      expect_true(all(is.finite(vcov(loo_fit))), info = paste(method, prior))
    }
  }
}


# Public gratia methods use the componentwise quantities while mgcv still
# exposes one native Pearson distance per observed composition.
if (
  requireNamespace("gratia", quietly = TRUE) &&
    utils::packageVersion("gratia") >= "0.12.1"
) {
  family <- logistic_normal(3L, refcat = 2L)
  set.seed(397)
  dat <- data.frame(x = runif(64L))
  eta <- with(dat, cbind(sin(2 * pi * x), x, -0.5, -0.8, 0.6))
  dat$y <- family$rd(eta, NULL, 1)
  colnames(dat$y) <- c("a", "b", "c")
  fit <- gam(
    logistic_normal_formula(y ~ s(x, k = 5), family),
    family = logistic_normal(3L, refcat = "b"),
    data = dat,
    method = "REML"
  )
  lp <- predict(fit, type = "link")
  fitted_distribution <- fit$family$gratia_diagnostics(lp, NULL, 1, fit$y, lp)
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 7)
  quantile <- gratia::quantile_residuals(fit, type = "quantile", seed = 7)
  expect_margin_equal(as.matrix(pit), fitted_distribution$cdf(fit$y))
  expect_margin_equal(as.matrix(quantile), qnorm(as.matrix(pit)))
  expect_length(residuals(fit, type = "pearson"), nrow(dat))
  for (type in c("response", "pearson", "pit", "quantile")) {
    plots <- gratia::appraise(fit, type = type, n_simulate = 3L, seed = 7)
    expect_inherits(
      plots,
      "patchwork",
      info = paste("type", type)
    )
  }
}
