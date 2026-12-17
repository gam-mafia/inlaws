source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-dirmult.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Fix both penalties for the default and EFS optimisers. Both must
# return the same smooths with a constant concentration.
Gfix <- gam(
  list(y ~ s(x, k = 5), ~ s(x, k = 5), ~1),
  family = dirmult(2),
  data = d,
  method = "REML",
  fit = FALSE
)
bfix <- gam(G = Gfix, method = "REML", sp = c(0.5, 2))
expect_numeric_equal(bfix$full.sp, c(0.5, 2), tolerance = 1e-12)
bfix_efs <- gam(G = Gfix, method = "REML", sp = c(0.5, 2), optimizer = "efs")
expect_numeric_equal(coef(bfix_efs), coef(bfix), tolerance = 1e-6)

# Estimate the second penalty only. EFS rejects this combination.
bmix <- gam(G = Gfix, method = "REML", sp = c(0.5, -1))
expect_numeric_equal(bmix$full.sp[1], 0.5, tolerance = 1e-12)
expect_length(bmix$sp, 1L)
expect_true(bmix$outer.info$conv == "full convergence")
expect_error(
  gam(G = Gfix, sp = c(0.5, -1), method = "REML", optimizer = "efs"),
  "all smoothing parameters",
  fixed = TRUE
)

# Share a smooth between category logits so standard errors depend on
# the covariance of the shared coefficients.
bs <- gam(
  list(y ~ 1, ~1, ~1, 1 + 2 ~ s(x, k = 5) - 1),
  family = dirmult(2),
  data = d,
  method = "REML"
)
expect_true(all(is.finite(
  predict(bs, type = "response", se.fit = TRUE)$se.fit
)))

# A missing count or covariate excludes a whole observation. Restore
# the omitted rows when predicting with na.exclude.
dm <- d
dm$y[4, 2] <- NA
dm$x[8] <- NA
bm <- gam(
  list(y ~ x, ~x, ~z),
  family = dirmult(2),
  data = dm,
  method = "REML",
  na.action = na.exclude
)
expect_true(nrow(bm$y) == n - 2L)
expect_true(nrow(predict(bm, type = "response")) == n)
expect_true(all(is.na(predict(bm, type = "response")[c(4, 8), ])))

# Giving ten rows zero weight should match removing them.
dw <- d
dw$w <- rep(1, n)
dw$w[1:10] <- 0
bz <- gam(
  list(y ~ 1, ~1, ~1),
  family = dirmult(2),
  data = dw,
  weights = w,
  method = "REML"
)
bsub <- gam(
  list(y ~ 1, ~1, ~1),
  family = dirmult(2),
  data = d[-(1:10), ],
  method = "REML"
)
expect_numeric_equal(coef(bz), coef(bsub), tolerance = 1e-6)

# Estimate a third smooth for concentration and check its relationship
# to the simulated concentration on the link scale.
bphi <- gam(
  list(y ~ s(x, k = 5), ~ s(x, k = 5), ~ s(z, k = 5)),
  family = dirmult(2),
  data = d,
  method = "REML"
)
expect_true(all(is.finite(coef(bphi))))
expect_true(cor(predict(bphi)[, 3], truth[, 3]) > 0.8)
