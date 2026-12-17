mu <- c(0.3, 1.2, 4, 5)
k <- c(0.4, 1, 2.6, 5)
q <- c(0.001, 0.5, 3, 8)
lambda <- mu / gamma(1 + 1 / k)
p <- c(1e-14, 0.03, 0.8, 1 - 1e-10)
f <- weibulls()
for (tail in c(FALSE, TRUE)) {
  for (logp in c(FALSE, TRUE)) {
    pp <- if (logp) log(p) else p
    expect_equal(
      f$cdf(q, cbind(mu, k), logp = logp, lower.tail = tail),
      pweibull(q, k, lambda, lower.tail = tail, log.p = logp),
      tolerance = 1e-8,
      check.attributes = FALSE,
      info = paste("tail", tail, "logp", logp)
    )
    expect_equal(
      f$qf(pp, cbind(mu, k), log.p = logp, lower.tail = tail),
      qweibull(pp, k, lambda, lower.tail = tail, log.p = logp),
      tolerance = 1e-8,
      check.attributes = FALSE,
      info = paste("tail", tail, "logp", logp)
    )
    for (j in seq_along(k)) {
      g <- weibull(k[j])
      expect_equal(
        g$cdf(q, mu, logp = logp, lower.tail = tail),
        f$cdf(q, cbind(mu, k[j]), logp = logp, lower.tail = tail),
        tolerance = 1e-8,
        check.attributes = FALSE,
        info = paste("tail", tail, "logp", logp, "j", j)
      )
      expect_equal(
        g$qf(pp, mu, log.p = logp, lower.tail = tail),
        f$qf(pp, cbind(mu, k[j]), log.p = logp, lower.tail = tail),
        tolerance = 1e-8,
        check.attributes = FALSE,
        info = paste("tail", tail, "logp", logp, "j", j)
      )
    }
  }
}
set.seed(17)
draw <- f$rd(cbind(mu, k), wt = 8, scale = 2)
set.seed(17)
expect_equal(
  draw,
  qweibull(runif(length(mu)), k, lambda),
  tolerance = 1e-8,
  check.attributes = FALSE
)
diag <- f$gratia_diagnostics(cbind(mu, k), 1, 1, q, NULL)
expect_true(diag$continuous)
expect_equal(diag$mean, mu, tolerance = 1e-8, check.attributes = FALSE)
expect_equal(
  diag$variance,
  lambda^2 * (gamma(1 + 2 / k) - gamma(1 + 1 / k)^2),
  tolerance = 1e-8,
  check.attributes = FALSE
)

g <- weibull(1)
expect_equal(
  g$cdf(q, mu),
  pexp(q, rate = 1 / mu),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(
  g$qf(p, mu),
  qexp(p, rate = 1 / mu),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(g$variance(mu), mu^2, tolerance = 1e-8, check.attributes = FALSE)
expect_equal(
  g$aic(q, mu, wt = 1, dev = 0),
  -2 * sum(dexp(q, rate = 1 / mu, log = TRUE)),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(
  g$dev.resids(q, mu, 1),
  2 * (q / mu - 1 - log(q / mu)),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(
  g$cdf(c(-Inf, 0, Inf, NA_real_), mu),
  c(0, 0, 1, NA_real_),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(
  g$qf(c(0, 1), 1),
  c(0, Inf),
  tolerance = 1e-8,
  check.attributes = FALSE
)

# Work below the range of ordinary probabilities, and when gamma(1 + 1/k)
# overflows. A large mean and shape can have representable variance even

# though squared means overflow and squared coefficients of variation underflow.
expect_equal(
  g$cdf(g$qf(-1000, 1e+300, log.p = TRUE), 1e+300, logp = TRUE),
  -1000,
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(
  weibull(0.001)$cdf(1, 1, logp = TRUE, lower.tail = FALSE),
  -exp(0.001 * lgamma(1001)),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(
  weibull(1e+250)$variance(1e+250),
  pi^2 / 6,
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_identical(weibull(1e-200)$qf(c(0, 0.9, 1), 1), c(0, 0, Inf))

g <- weibull(-2)
expect_true(g$n.theta == 1L)
expect_equal(g$getTheta(TRUE), 2, tolerance = 1e-8, check.attributes = FALSE)
g$putTheta(log(3))
diag <- g$gratia_diagnostics(mu, 1, 1, q, NULL)
expect_equal(
  diag$cdf(q),
  weibull(3)$cdf(q, mu),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(
  diag$variance,
  g$variance(mu),
  tolerance = 1e-8,
  check.attributes = FALSE
)
