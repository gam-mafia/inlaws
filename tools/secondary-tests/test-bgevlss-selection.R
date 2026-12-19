source(
  system.file(
    "tinytest",
    "helpers-bgevlss.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Compare convergence and the independently reconstructed REML criterion
# under Newton, BFGS and extended Fellner-Schall updates.
newton <- check_reml(c("outer", "newton"))
bfgs <- check_reml(c("outer", "bfgs"))
efs <- check_reml("efs")
expect_close(as.numeric(newton$gcv.ubre), as.numeric(bfgs$gcv.ubre), 1e-6)
expect_close(as.numeric(newton$gcv.ubre), as.numeric(efs$gcv.ubre), 1e-4)

# From mgcv 1.9-5, gamma scales the proposed EFS update. The inner fits
# still use gamma = 1, so reconstruct ordinary REML at the selected penalty.
adjusted <- gam(
  form, family = f, data = d, method = "REML", optimizer = "efs", gamma = 1.5
)
expect_identical(adjusted$method, "REML")
expect_identical(adjusted$optimizer, "efs")
expect_identical(adjusted$outer.info$conv, "full convergence")
expect_close(as.numeric(adjusted$gcv.ubre), reml_score(adjusted))
if (packageVersion("mgcv") >= "1.9.5") {
  expect_true(adjusted$sp > efs$sp)
} else {
  expect_close(adjusted$sp, efs$sp)
}

# Let each leave-one-out criterion select its own smoothing parameter.
# Compare the reported criterion with a reconstruction from the
# deletion predictions. Exact and quadratic scores must differ.
cv <- lapply(c("NCV", "QNCV"), function(method) {
  b <- gam(form, family = f, data = d, method = method)
  expect_identical(b$outer.info$conv, "full convergence")
  validate_cv(b, method, seq_len(n), 1)
  validate_prediction(b, d)
  b
})
expect_true(abs(cv[[1]]$gcv.ubre - cv[[2]]$gcv.ubre) > 0.01)

# Explicit paired deletions, reordered predictions, fractional and zero weights.
# There is a fitted shape slope as well as offsets in all three predictors.
a <- seq_len(n)
idx <- c(seq(2, n, by = 2), seq(1, n, by = 2))
nei <- list(
  a = a,
  ma = seq(2, n, by = 2),
  d = idx,
  md = seq(2, n, by = 2),
  jackknife = FALSE
)
d$w <- rep(c(0, 0.5, 2, 1, 1, 1), length.out = n)
form[[3L]] <- ~ x + offset(o)
for (method in c("NCV", "QNCV")) {
  b <- gam(
    form,
    family = f,
    data = d,
    method = method,
    nei = nei,
    gamma = 1.1,
    weights = w
  )
  validate_cv(b, method, idx, 1.1)
}
expect_error(
  gam(form, family = f, data = d, method = "NCV", optimizer = "efs"),
  "requires BFGS"
)

# A plateau creates binding inequalities in the monotone location smooth.
if ("scasm" %in% getNamespaceExports("mgcv")) {
  set.seed(405)
  d <- data.frame(x = runif(n), z = runif(n), o = runif(n, -0.12, 0.12))
  d$y <- f$rd(cbind(
    4 * pmin(d$x, 0.45) + d$o,
    exp(d$o + 0.2 * d$z),
    exp(-1.3 + d$o)
  ))
  constrained <- list(
    y ~ s(x, bs = "sc", xt = "m+", k = 7) + offset(o),
    ~ z + offset(o),
    ~ offset(o)
  )
  # This tolerance exposes the difference between the final trial and returned fit.
  b <- mgcv::scasm(
    constrained,
    family = f,
    data = d,
    control = list(epsilon = 1e-6)
  )
  slack <- drop(b$Ain %*% coef(b) - b$bin)
  expect_identical(b$method, "REML")
  expect_identical(b$optimizer, "EFS")
  expect_true(isTRUE(b$outer.info$converged))
  expect_true(b$outer.info$niter > 1)
  expect_true(is.finite(b$gcv.ubre))
  expect_identical(unname(b$gcv.ubre), -b$laml)
  expect_true(all(slack >= -1e-8))
  expect_true(any(slack < 1e-8))
  expect_true(any(slack > 0.1))
  expect_true(length(attr(coef(b), "active")) > 0L)
  grid <- data.frame(x = seq(0, 1, length.out = 200), z = 0.5, o = 0)
  fitted_location <- predict(b, newdata = grid, type = "response")[, 1L]
  expect_true(min(diff(fitted_location)) > -1e-8)
  expect_true(diff(range(fitted_location)) > 1)
  validate_prediction(b, d, likelihood_tol = 1e-10)

  for (method in c("NCV", "QNCV")) {
    expect_error(
      mgcv::scasm(constrained, family = f, data = d, method = method),
      "REML/EFS",
      fixed = TRUE,
      info = method
    )
  }
}
