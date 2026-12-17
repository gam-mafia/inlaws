# Model the log mean with a smooth and an exposure offset.
# At dispersion one all model summaries must reproduce Poisson.
set.seed(12)
dat <- data.frame(x = runif(400), exposure = runif(400, 0.5, 2))
dat$y <- gpoisson(2)$rd(exp(0.4 + sin(6 * dat$x)) * dat$exposure)
form <- y ~ s(x, k = 6) + offset(log(exposure))
precise <- gam.control(epsilon = 1e-10, newton = list(conv.tol = 1e-10))
check_gp_fit <- function(method) {
  boundary <- gam(
    form,
    data = dat,
    family = gpoisson(1),
    method = method,
    control = precise
  )
  poisson_fit <- gam(
    form,
    data = dat,
    family = poisson(),
    method = method,
    control = precise
  )
  expect_gp_equal(coef(boundary), coef(poisson_fit), 1e-5)
  expect_gp_equal(logLik(boundary), logLik(poisson_fit), 1e-7)
  expect_gp_equal(deviance(boundary), deviance(poisson_fit), 1e-7)
  expect_gp_equal(boundary$null.deviance, poisson_fit$null.deviance, 1e-6)
  expect_gp_equal(boundary$sp, poisson_fit$sp, 1e-5)
  expect_gp_equal(boundary$Vp, poisson_fit$Vp, 1e-5)

  # Estimating dispersion on the same counts should give a value
  # above one, finite residuals and the direct GP-1 likelihood.
  fit <- gam(form, data = dat, family = gpoisson(), method = method)
  expect_true(fit$converged)
  expect_true(fit$family$getTheta(TRUE) > 1)
  expect_true(all(is.finite(predict(fit, se.fit = TRUE)$se.fit)))
  expect_true(fit$sig2 == 1)
  for (type in c("response", "pearson", "deviance", "working")) {
    expect_true(all(is.finite(residuals(fit, type = type))), info = type)
  }
  expect_gp_equal(
    as.numeric(logLik(fit)),
    sum(ll(dat$y, fitted(fit), fit$family$getTheta()))
  )
}

high_counts <- function() {
  # Higher count rates keep the linear ML fits away
  # from near-zero fitted means. The likelihood optimiser uses X directly.
  set.seed(52)
  dat <- data.frame(x = runif(400), exposure = runif(400, 0.8, 1.2))
  dat$y <- gpoisson(2)$rd(exp(4 + 0.4 * dat$x) * dat$exposure)
  X <- model.matrix(~x, dat)
  off <- log(dat$exposure)
  list(data = dat, X = X, offset = off)
}
