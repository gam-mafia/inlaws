# Fit both REML optimisers to the same data. The default Newton algorithm
# uses the curvature of the criterion, whereas BFGS approximates it.
check_gamma_optimisers <- function(model, dat, family) {
  newton <- gam(model, data = dat, family = family, method = "REML")
  bfgs <- gam(
    model, data = dat, family = family, method = "REML",
    optimizer = c("outer", "bfgs")
  )
  check_gamma_fit(newton, dat, "REML", "Newton")
  check_gamma_fit(bfgs, dat, "REML", "BFGS")
  expect_numeric_equal(coef(newton), coef(bfgs), tolerance = 0.001)
}

# Select smoothing parameters using each criterion, first leaving out one
# observation at a time, then deleting a group and scoring its members in
# reverse order. This exercises the mapping from deletion to prediction rows.
check_gamma_selection <- function(model, dat, family, group_size) {
  rows <- seq_len(nrow(dat))
  ends <- seq.int(group_size, nrow(dat), by = group_size)
  groups <- matrix(rows, nrow = group_size)
  neighbours <- list(
    a = rows,
    ma = ends,
    d = as.vector(apply(groups, 2, rev)),
    md = ends,
    jackknife = FALSE
  )
  for (method in c("NCV", "QNCV")) {
    loo <- gam(model, data = dat, family = family, method = method)
    check_gamma_fit(loo, dat, method, paste(method, "leave one out"))
    grouped <- gam(
      model, data = dat, family = family, method = method, nei = neighbours
    )
    check_gamma_fit(grouped, dat, method, paste(method, "grouped"))
  }
}

# Excluding a missing covariate should remove its row from the likelihood
# but restore the placeholder in the reported residuals.
check_gamma_missing <- function(model, dat, family) {
  dat$x[1] <- NA
  fit <- gam(
    model, data = dat, family = family, method = "REML", na.action = na.exclude
  )
  expect_equal(nobs(fit), nrow(dat) - 1L)
  expect_length(residuals(fit), nrow(dat))
  expect_true(is.na(residuals(fit)[1]))
}
