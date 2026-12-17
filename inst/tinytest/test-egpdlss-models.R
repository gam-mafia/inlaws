source("helpers.R", local = TRUE)

source("helpers-egpdlss.R", local = TRUE)

# The weighted REML fit exercises prediction, the weighted log likelihood
# and the native probability integral transform used by gratia.
b <- gam(form, family = f, data = d, weights = w, method = "REML")
expect_identical(b$method, "REML")
expect_identical(b$outer.info$conv, "full convergence")
check_fit(b)

if (
  requireNamespace("gratia", quietly = TRUE) &&
    "quantile_residuals" %in% getNamespaceExports("gratia")
) {
  expect_numeric_equal(
    gratia::quantile_residuals(b, type = "pit"),
    f$cdf(d$y, fitted(b)),
    tolerance = 1e-7
  )
}
