# Allow a small absolute error near zero and a relative error for large
# likelihoods and derivatives. Check shapes before comparing entries.
expect_close <- function(actual, expected, tol = 1e-6, info = NA_character_) {
  expect_identical(dim(actual), dim(expected), info = info)
  expect_true(all(is.finite(actual)), info = info)
  expect_true(all(is.finite(expected)), info = info)
  expect_true(
    max(abs(actual - expected) / (1 + abs(expected))) < tol,
    info = info
  )
}

# Quantiles at the boundaries may be infinite. Check signs and missing
# values separately before applying the absolute tolerance to finite entries.
expect_margin_equal <- function(
  actual,
  expected,
  tol = 1e-6,
  info = NA_character_
) {
  finite <- is.finite(expected)
  infinite <- is.infinite(expected)
  expect_identical(dim(actual), dim(expected), info = info)
  expect_true(all(is.na(actual) == is.na(expected)), info = info)
  expect_true(all(actual[infinite] == expected[infinite]), info = info)
  expect_true(all(abs(actual[finite] - expected[finite]) <= tol), info = info)
}
