source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-hurdle-positive.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Estimate separate smooths for the positive mean and zero probability.
# Leave out pairs for NCV and score the rows in reverse order. QNCV
# uses the default single-observation deletion scheme.
for (parameter in names(cases)) {
  case <- cases[[parameter]]
  dat <- simulate_hurdle(case)
  observed <- dat[complete.cases(dat), , drop = FALSE]
  smooths <- forms
  smooths[[1L]] <- y ~ s(x, k = 6) + offset(mean_offset)
  smooths[[3L]] <- ~ s(x, k = 6) + offset(zero_offset)
  rows <- seq_len(nrow(observed))
  group_ends <- seq.int(2L, length(rows), by = 2L)
  nei <- list(
    a = rows,
    ma = group_ends,
    d = as.vector(matrix(rows, nrow = 2L)[2:1, ]),
    md = group_ends
  )
  for (method in c("REML", "NCV", "QNCV")) {
    smoothed <- mgcv::gam(
      smooths,
      data = observed,
      weights = weight,
      family = case$family(),
      method = method,
      nei = if (method == "NCV") nei else NULL
    )
    expect_identical(
      smoothed$method,
      method,
      info = paste("parameter", parameter, "method", method)
    )
    expect_length(
      smoothed$sp,
      2L,
      info = paste("parameter", parameter, "method", method)
    )
    expect_true(
      all(is.finite(smoothed$sp)),
      info = paste("parameter", parameter, "method", method)
    )
    expect_true(
      all(smoothed$sp > 0),
      info = paste("parameter", parameter, "method", method)
    )
    check_log_likelihood(smoothed, observed, case)
  }
}
