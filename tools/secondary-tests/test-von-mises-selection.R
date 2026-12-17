source(
  system.file(
    "tinytest",
    "helpers-von-mises.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# The two free smoothing parameters are selected separately by each
# criterion. Check both the held-out and quadratic scores for samples
# in degrees as well as radians.
ncv <- fit_angles("NCV")
qncv <- fit_angles("QNCV")
expect_true(abs(ncv$gcv.ubre - qncv$gcv.ubre) > 1e-4)
check_degrees("NCV", ncv)
check_degrees("QNCV", qncv)

# Cross-check Newton's REML score with BFGS on the same data.
reml <- fit_angles("REML")
bfgs <- gam(
  form,
  data = d,
  family = f,
  method = "REML",
  optimizer = c("outer", "bfgs")
)
expect_identical(bfgs$outer.info$conv, "full convergence")
expect_close(as.numeric(bfgs$gcv.ubre), reml_score(bfgs))
expect_close(as.numeric(bfgs$gcv.ubre), as.numeric(reml$gcv.ubre))

# For each local group, delete three rows and score on the fourth. Include
# zero and fractional weights in both the deleted and scored rows.
idx <- order(d$x)
score_rows <- seq(4L, n, by = 4L)
nei <- list(
  a = idx[-score_rows],
  ma = 3L * seq_along(score_rows),
  d = idx[score_rows],
  md = seq_along(score_rows),
  jackknife = FALSE
)
d$w <- rep_len(c(0, 0.5, 1, 1.5, 2, 1, 1), n)
for (method in c("NCV", "QNCV")) {
  fit <- gam(
    form,
    data = d,
    family = f,
    method = method,
    nei = nei,
    weights = w,
    gamma = 1.15
  )
  expect_identical(fit$method, method, info = method)
  expect_length(fit$sp, 2L, info = method)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0), info = method)
  expect_close(
    as.numeric(fit$gcv.ubre),
    cv_score(fit, nei$d, gamma = 1.15),
    info = method
  )
}
