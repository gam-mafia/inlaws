source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

dat <- hp_data(260L)

# Fit a single dispersion coefficient in the presence of offsets -----------

# The dispersion predictor has no smooth. Its only variation across rows
# should be the known offset, even while BFGS selects the mean smoothness.
constant_fit <- gam(
  list(
    y ~ s(x, k = 5) + offset(mean_offset),
    ~ 1 + offset(dispersion_offset)
  ),
  data = dat,
  family = hyper_poissonls(),
  method = "REML",
  optimizer = c("outer", "bfgs")
)
expect_true(all(is.finite(coef(constant_fit))))
expect_identical(constant_fit$outer.info$conv, "full convergence")
log_sigma <- log(fitted(constant_fit)[, "sigma"])
dispersion_intercept <- log_sigma - dat$dispersion_offset
expect_true(diff(range(dispersion_intercept)) < 1e-10)

# Share one smooth between mean and dispersion ----------------------------

# These predictors share coefficients through the third formula. Each
# response-scale prediction and standard error must still use its own link
# predictor and offset, including the contribution from the shared smooth.
shared_fit <- gam(
  list(
    y ~ 1 + offset(mean_offset),
    ~ z + offset(dispersion_offset),
    1 + 2 ~ s(x, k = 5) - 1
  ),
  data = dat,
  family = hyper_poissonls(),
  method = "REML"
)
expect_identical(shared_fit$outer.info$conv, "full convergence")
expect_true(all(is.finite(shared_fit$Vp)))

new_data <- dat[1:7, ]
link <- predict(shared_fit, newdata = new_data, type = "link", se.fit = TRUE)
response <- predict(
  shared_fit, newdata = new_data, type = "response", se.fit = TRUE
)
expect_numeric_equal(response$fit, exp(link$fit), tolerance = 1e-5)
expect_numeric_equal(
  response$se.fit, response$fit * link$se.fit, tolerance = 1e-5
)

# A shared intercept belongs to the mean even if the first formula omits
# it. Hold dispersion fixed and maximise the independently normalised mass
# over the mean intercept. The saturated likelihood cancels in the change
# from fitted to null deviance.
shared_intercept <- gam(
  list(
    y ~ 0 + x + offset(mean_offset),
    ~ 0 + z + offset(dispersion_offset),
    1 + 2 ~ 1
  ),
  data = dat,
  family = hyper_poissonls(),
  method = "REML"
)
null_loglik <- function(intercept) {
  eta <- cbind(intercept + dat$mean_offset, shared_intercept$linear.predictors[, 2L])
  sum(hp_log_mass(dat$y, eta))
}
best <- optimize(null_loglik, c(-3, 3), maximum = TRUE, tol = 1e-8)
expect_numeric_equal(
  shared_intercept$null.deviance,
  deviance(shared_intercept) + 2 * (as.numeric(logLik(shared_intercept)) - best$objective),
  tolerance = 1e-7
)

# Link penalties without sharing coefficients ----------------------------

# The two smooths in the mean share an id, reducing the number of free
# smoothing parameters from three to two. BFGS must accept the reduced map
# rejected by EFS in the primary tests.
linked_setup <- gam(
  list(y ~ s(x, k = 5, id = 1) + s(z, k = 5, id = 1), ~ s(z, k = 4)),
  data = dat,
  family = hyper_poissonls(),
  method = "REML",
  fit = FALSE
)
linked_fit <- gam(
  G = linked_setup,
  optimizer = c("outer", "bfgs"),
  method = "REML"
)
expect_length(linked_fit$sp, 2L)
expect_true(all(is.finite(coef(linked_fit))))
