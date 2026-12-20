# Duplicating the complete validation design multiplies its summed
# criterion, gradient and curvature, with no new independent samples.
expect_repeated_ncv <- function(fit, base, times) {
  label <- paste(fit$family$family, fit$method, times, "copies")
  expect_identical(fit$outer.info$conv, "full convergence", info = label)
  expect_numeric_equal(attr(fit$NCV, "mean.repeats"), times, 1e-12, info = label)
  expect_max_error(fit$NCV, times * base$NCV, 1e-8, info = label)
  expect_max_error(fit$gcv.ubre, times * base$gcv.ubre, 1e-8, info = label)
  expect_max_error(fit$NCV1, times * base$NCV1, 1e-5, info = label)
  for (field in c("grad", "hess", "score.hist"))
    expect_max_error(fit$outer.info[[field]], times * base$outer.info[[field]],
                     1e-5, info = paste(label, field))
  expect_max_error(log(fit$sp), log(base$sp), 1e-5, info = label)
  expect_max_error(fitted(fit), fitted(base), 1e-6, info = label)
  h <- as.matrix(attr(base$NCV, "eta.cv"))
  expected <- h[rep(seq_len(nrow(h)), times), , drop = FALSE]
  expect_max_error(attr(fit$NCV, "eta.cv"), expected, 1e-6, info = label)
  for (field in c("Vg", "V.sp", "Vp", "Vc", "edf2")) {
    expect_true(length(base[[field]]) > 0L, info = paste(label, field))
    expect_max_error(fit[[field]], base[[field]], 1e-5, info = paste(label, field))
  }
  extra <- function(m) vcov(m, unconditional = TRUE) - vcov(m)
  expect_true(sum(diag(extra(base))) > 0, info = label)
  expect_max_error(extra(fit), extra(base), 1e-6, info = label)
}
