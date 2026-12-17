# Two independent covariates and offsets distinguish the log mean
# and the log size. A larger size reduces the extra-Poisson variance.
set.seed(723)
n <- 700L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.4, 0.4),
  b = runif(n, -0.2, 0.2)
)
d$mu <- exp(1 + 0.7 * sin(2 * pi * d$x) + d$a)
d$theta <- exp(0.5 + 1.5 * d$z + d$b)
d$y <- rnbinom(n, mu = d$mu, size = d$theta)
form <- list(y ~ s(x, k = 7) + offset(a), ~ s(z, k = 5) + offset(b))
control <- gam.control(efs.tol = 1e-5)

# Compare the fitted log likelihood with the negative binomial mass.
check_nbls_fit <- function(fit) {
  expect_true(all(is.finite(coef(fit))))
  expect_true(all(is.finite(fit$Vp)))
  expect_true(all(fit$fitted.values > 0))
  expect_true(all(is.finite(fit$sp)))
  expect_identical(fit$outer.info$conv, "full convergence")
  expect_max_error(
    fit$l,
    sum(dnbinom(
      d$y,
      mu = fit$fitted.values[, 1],
      size = fit$fitted.values[, 2],
      log = TRUE
    )),
    tolerance = 1e-6
  )
  expect_max_error(
    predict(fit, type = "response"),
    fit$fitted.values,
    tolerance = 1e-6
  )
}
