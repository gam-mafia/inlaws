source("helpers.R", local = TRUE)

# Unit dispersion reduces the location-scale distribution to Poisson.
f <- cmpls()
m <- c(0.01, 0.3, 2, 10)
expect_reference_equal(f$cdf(2, cbind(m, 1)), ppois(2, m), tolerance = 2e-5)
expect_reference_equal(f$qf(0.8, cbind(m, 1)), qpois(0.8, m), tolerance = 2e-5)
expect_reference_equal(
  f$cdf(2, cbind(m, 1), logp = TRUE),
  ppois(2, m, log.p = TRUE),
  tolerance = 2e-5
)
expect_true(f$qf(1, cbind(0, 2)) == 0)
expect_true(is.infinite(f$qf(1, cbind(2, 2))))
expect_true(f$qf(0, cbind(2, 2)) == 0)
expect_true(is.na(f$cdf(NA, cbind(2, 2))))
expect_true(is.na(f$cdf(2, cbind(NA, 2))))
expect_length(f$rd(matrix(numeric(), 0, 2)), 0)

# For fixed dispersion the single-predictor family gives the same CDF and quantiles.
for (nu in c(0.3, 1, 4)) {
  expect_reference_equal(
    f$cdf(3, cbind(m, nu)),
    cmp(nu)$cdf(3, m),
    tolerance = 2e-5,
    info = paste("nu", nu)
  )
  expect_reference_equal(
    f$qf(0.7, cbind(m, nu)),
    cmp(nu)$qf(0.7, m),
    tolerance = 2e-5,
    info = paste("nu", nu)
  )
}

# Use distinct offsets for mean and dispersion. The likelihood below
# includes the row weights when estimating both coefficient blocks.
set.seed(937)
n <- 100
d <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.1, 0.1),
  b = runif(n, -0.1, 0.1)
)
d$y <- f$rd(cbind(exp(1 + 0.5 * d$x + d$a), exp(0.2 + 0.5 * d$z + d$b)))
d$w <- rep(c(0, 0.5, 1, 2), length.out = n)

# Unpenalized fit agrees with direct likelihood optimization.
a <- gam(
  list(y ~ x + offset(a), ~ z + offset(b)),
  data = d,
  weights = w,
  family = f,
  method = 'REML'
)
X <- predict(a, type = 'lpmatrix')
obj <- function(beta) -f$ll(d$y, X, beta, d$w, f, offset = list(d$a, d$b))$l
ref <- optim(coef(a), obj, method = 'BFGS', control = list(reltol = 1e-10))
expect_reference_equal(coef(a), ref$par, tolerance = 1e-4)
expect_reference_equal(as.numeric(logLik(a)), -ref$value, tolerance = 2e-5)
expect_reference_equal(
  predict(a, type = "response"),
  fitted(a),
  tolerance = 2e-5
)
expect_reference_equal(
  predict(a, type = "response"),
  exp(predict(a, type = "link")),
  tolerance = 2e-5
)
expect_identical(colnames(fitted(a)), c("mu", "nu"))
expect_true(all(is.finite(predict(a, se.fit = TRUE, type = "response")$se.fit)))
expect_true(all(is.finite(residuals(a))))
expect_true(all(is.finite(residuals(a, type = "pearson"))))
expect_true(is.finite(a$null.deviance))
expect_true(is.finite(AIC(a)))
expect_error(cmpls(link = "log"), "two")
expect_error(cmpls(control = list(typo = 1)), "control")
expect_error(f$qf(1.1, cbind(1, 1)), "probabilities")
expect_error(f$cdf(1, cbind(1, 0)), "positive")
expect_error(
  gam(
    list(y ~ 1, ~1),
    data = data.frame(y = rep(0, 10)),
    family = f,
    method = "REML"
  ),
  "all-zero"
)
expect_error(
  gam(
    list(y ~ 1, ~1),
    data = data.frame(y = c(0, 0.5, 2, 3)),
    family = f,
    method = "REML"
  ),
  "integer"
)
