# Retain the reference scale when values are close to zero. Compare
# only the numbers here, including when a quantile is infinite.
expect_gp_equal <- function(
  actual,
  expected,
  tolerance = 1e-7,
  info = NA_character_
) {
  scale <- max(1, mean(abs(expected[is.finite(expected)])))
  expect_equal(
    as.numeric(actual),
    as.numeric(expected),
    tolerance = tolerance,
    scale = scale,
    info = info
  )
}

ll <- getFromNamespace(".gpoisson_logpmf", "inlaws")
