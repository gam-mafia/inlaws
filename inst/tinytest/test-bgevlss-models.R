source("helpers-bgevlss.R", local = TRUE)

# Fit the default Newton model and check both the reported REML score
# and the PIT based on the fitted response distribution.
fit <- check_reml(c("outer", "newton"))
if (
  requireNamespace("gratia", quietly = TRUE) &&
    "quantile_residuals" %in% getNamespaceExports("gratia")
) {
  pit <- f$cdf(d$y, fitted(fit))
  expect_close(as.numeric(gratia::quantile_residuals(fit, type = "pit")), pit)
}

# Other outer optimisers cannot provide the required objective scale.
for (opt in c("nlm", "optim")) {
  expect_error(
    gam(
      form,
      family = f,
      data = d,
      method = "REML",
      optimizer = c("outer", opt)
    ),
    "required objective scale",
    info = opt
  )
}

# Without penalties, evaluate both criteria with covariance disabled.
linear <- list(y ~ x + offset(o), ~ z + offset(o), ~ offset(o))
for (method in c("NCV", "QNCV")) {
  b <- gam(
    linear,
    family = f,
    data = d,
    method = method,
    nei = list(jackknife = FALSE)
  )
  validate_cv(b, method, seq_len(n), 1)
}
