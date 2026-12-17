source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-betabinomial.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Check the same REML fit under Newton and BFGS before using the fitted
# penalties to compare approximate NCV against explicit deletion fits.
newton <- gam(form, data = d, family = family, method = "REML")
bfgs <- gam(
  form,
  data = d,
  family = family,
  method = "REML",
  optimizer = c("outer", "bfgs")
)
for (fit in list(newton, bfgs)) {
  expect_true(fit$outer.info$conv == "full convergence")
  expect_true(all(is.finite(fit$Vp)))
  expect_true(fit$method == "REML")
  expect_length(fit$y, n)
}
expect_max_error(newton$gcv.ubre, bfgs$gcv.ubre, tolerance = 1e-5)
expect_max_error(newton$fitted.values, bfgs$fitted.values, tolerance = 0.002)
expect_true(is.null(family$trials))

# NCV optimizes both predictors. Repeated prediction indices exercise the row
# adapter, and varying trial totals would expose accidental column indexing.
nei <- list(
  a = as.integer(c(1, 2, 3, 4, 5, 6)),
  ma = c(2L, 4L, 6L),
  d = c(1L, 2L, 3L, 3L, 6L),
  md = c(2L, 4L, 5L)
)
counts_ncv <- gam(form, data = d, family = family, method = "NCV")
expect_true(counts_ncv$method == "NCV")
expect_true(counts_ncv$outer.info$conv == "full convergence")
expect_true(all(is.finite(counts_ncv$Vp)))
expect_true(is.finite(counts_ncv$gcv.ubre))
proportions_ncv <- gam(
  propform,
  data = d,
  weights = m,
  family = family,
  method = "NCV"
)
expect_max_error(coef(counts_ncv), coef(proportions_ncv), tolerance = 1e-6)

# With the REML penalties fixed, compute the held-out log mass by refitting
# after each deletion. Row 3 occurs twice in the prediction index.
fixed_ncv <- gam(
  form,
  data = d,
  family = family,
  method = "NCV",
  nei = nei,
  sp = newton$sp
)
exact <- 0
for (k in 1:3) {
  a <- nei$a[seq.int(c(0, nei$ma)[k] + 1L, nei$ma[k])]
  ix <- nei$d[seq.int(c(0, nei$md)[k] + 1L, nei$md[k])]
  fit <- gam(
    form,
    data = d[-a, ],
    family = family,
    method = "REML",
    sp = newton$sp
  )
  pp <- predict(fit, newdata = d[ix, ], type = "response")
  aa <- pp[, 1] * pp[, 2]
  bb <- (1 - pp[, 1]) * pp[, 2]
  exact <- exact -
    sum(
      lchoose(d$m[ix], d$y[ix]) +
        lbeta(d$y[ix] + aa, d$m[ix] - d$y[ix] + bb) -
        lbeta(aa, bb)
    )
}
expect_max_error(fixed_ncv$gcv.ubre, exact, tolerance = 0.002)
quadratic <- gam(form, data = d, family = family, method = "QNCV")
expect_true(quadratic$method == "QNCV")
expect_true(is.finite(quadratic$gcv.ubre))

# A term shared by both predictors exercises the fourth-order overlap fix in
# the complete REML optimizer, rather than only in likelihood contractions.
set.seed(4)
ds <- data.frame(x = runif(300), z = runif(300), w = runif(300))
u <- plogis(0.3 + sin(6 * ds$x) + 0.2 * sin(6 * ds$w))
p <- exp(1 + 0.4 * ds$z + 0.2 * sin(6 * ds$w))
ds$y <- rbinom(300, 20, rbeta(300, u * p, (1 - u) * p))
shared <- list(
  cbind(y, 20 - y) ~ s(x, k = 5),
  ~ s(z, k = 4),
  1 + 2 ~ s(w, k = 4) - 1
)
shared_newton <- gam(shared, data = ds, family = family, method = "REML")
shared_bfgs <- gam(
  shared,
  data = ds,
  family = family,
  method = "REML",
  optimizer = c("outer", "bfgs")
)
shared_ncv <- gam(shared, data = ds, family = family, method = "NCV")
expect_true(shared_newton$outer.info$conv == "full convergence")
expect_true(shared_bfgs$outer.info$conv == "full convergence")
expect_true(shared_ncv$outer.info$conv == "full convergence")
expect_max_error(shared_newton$gcv.ubre, shared_bfgs$gcv.ubre, tolerance = 1e-5)
restarted <- gam(
  shared,
  data = ds,
  family = family,
  method = "REML",
  sp = shared_newton$sp,
  start = coef(shared_newton)
)
expect_max_error(coef(restarted), coef(shared_newton), tolerance = 1e-5)
