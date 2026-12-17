source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

# Draw underdispersed and overdispersed counts at the same exposures.
set.seed(240925)
dat <- data.frame(x = runif(90), exposure = runif(90, 0.5, 2))
dat$mu <- exp(0.3 + sin(6 * dat$x)) * dat$exposure
form <- y ~ s(x, k = 6) + offset(log(exposure))

# Smooth-model recovery and independent family state when reusing an object.
set.seed(81)
dat$y <- cmp(2)$rd(dat$mu)
fam <- cmp()
underdispersed <- gam(form, data = dat, family = fam, method = "REML")
first_dispersion <- underdispersed$family$getTheta(TRUE)
expect_true(underdispersed$converged)
expect_true(first_dispersion > 0.8)
expect_true(first_dispersion < 5)
expect_true(sqrt(mean((log(fitted(underdispersed)) - log(dat$mu))^2)) < 0.6)
dat$y <- cmp(0.5)$rd(dat$mu)
overdispersed <- gam(form, data = dat, family = fam, method = "REML")
expect_true(overdispersed$converged)
expect_true(overdispersed$family$getTheta(TRUE) < 1)
expect_identical(first_dispersion, underdispersed$family$getTheta(TRUE))
expect_true(fam$getTheta(TRUE) == 1)

# Both bam fitters must retain their fitted dispersion without modifying the
# template or a previous fit, including when finalizing likelihood diagnostics.
set.seed(31)
dat <- data.frame(x = runif(45))
dat$y <- cmp(0.65)$rd(exp(1 + sin(6 * dat$x)))
fam <- cmp(-0.8)
ordinary <- bam(y ~ s(x, k = 5), data = dat, family = fam, scale = 1)
first_dispersion <- ordinary$family$getTheta(TRUE)
discrete <- bam(
  y ~ s(x, k = 5),
  data = dat,
  family = fam,
  scale = 1,
  discrete = TRUE
)
expect_true(abs(first_dispersion - 0.8) > 0.01)
expect_identical(first_dispersion, ordinary$family$getTheta(TRUE))
expect_true(fam$getTheta(TRUE) == 0.8)
for (fit in list(ordinary, discrete)) {
  ll <- -fit$family$aic(
    dat$y,
    fitted(fit),
    wt = fit$prior.weights,
    dev = deviance(fit)
  ) /
    2
  expect_reference_equal(as.numeric(logLik(fit)), ll, tolerance = 1e-7)
  expect_reference_equal(deviance(fit), sum(residuals(fit)^2), tolerance = 1e-7)
}
