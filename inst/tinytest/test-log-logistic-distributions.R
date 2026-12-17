source("helpers.R", local = TRUE)

for (s in c(0.001, 0.1, 0.3, 0.49, 0.5, 0.8, 0.99)) {
  mu <- c(0.5, 1, 3)
  loc <- log(mu * sinpi(s) / (pi * s))
  f <- log_logistic(s)
  g <- log_logisticls()
  pars <- cbind(mu, s)
  for (lt in c(TRUE, FALSE)) {
    for (lp in c(TRUE, FALSE)) {
      p <- c(0.01, 0.4, 0.99)
      if (lp) {
        p <- log(p)
      }
      q <- f$qf(p, mu, lower.tail = lt, log.p = lp)
      expect_numeric_equal(
        q,
        exp(qlogis(p, loc, s, lower.tail = lt, log.p = lp)),
        tolerance = 1e-8
      )
      expect_numeric_equal(
        f$cdf(q, mu, lower.tail = lt, logp = lp),
        p,
        tolerance = 1e-7
      )
      expect_numeric_equal(
        g$qf(p, pars, lower.tail = lt, log.p = lp),
        q,
        tolerance = 1e-8
      )
      expect_numeric_equal(
        g$cdf(q, pars, lower.tail = lt, logp = lp),
        p,
        tolerance = 1e-7
      )
    }
  }
  expect_numeric_equal(f$cdf(c(-1, 0, Inf), mu), c(0, 0, 1), tolerance = 1e-8)
  expect_numeric_equal(f$qf(c(0, 1), 1), c(0, Inf), tolerance = 1e-8)
  expect_numeric_equal(
    f$cdf(c(0, Inf), 1, logp = TRUE),
    c(-Inf, 0),
    tolerance = 1e-8
  )
  # Deep log tails without cancellation from subtracting a CDF from one.
  for (lt in c(TRUE, FALSE)) {
    lp <- c(-50, -100, -500)
    q <- f$qf(lp, mu, lower.tail = lt, log.p = TRUE)
    expect_numeric_equal(
      f$cdf(q, mu, lower.tail = lt, logp = TRUE),
      lp,
      tolerance = 1e-7
    )
  }
  set.seed(17)
  a <- f$rd(mu)
  set.seed(17)
  expect_numeric_equal(a, exp(rlogis(length(mu), loc, s)), tolerance = 1e-8)
  set.seed(17)
  expect_numeric_equal(a, g$rd(pars), tolerance = 1e-8)
  expect_numeric_equal(
    f$qf(0.7, mu, wt = 100, scale = 42),
    f$qf(0.7, mu),
    tolerance = 1e-8
  )
  expect_numeric_equal(
    g$cdf(mu, pars, wt = 100, scale = 42),
    g$cdf(mu, pars),
    tolerance = 1e-8
  )
  if (s < 0.5) {
    expect_numeric_equal(
      f$variance(mu),
      mu^2 * (tan(pi * s) / (pi * s) - 1),
      tolerance = 1e-8
    )
  } else {
    expect_true(all(is.infinite(f$variance(mu))))
  }
}

# Integrate in log-response coordinates, with independent logistic density.
for (s in c(0.1, 0.3, 0.7)) {
  mu <- 2
  loc <- log(mu * sinpi(s) / (pi * s))
  expect_numeric_equal(
    integrate(function(z) dlogis(z, loc, s), -100, 100, rel.tol = 1e-10)$value,
    1,
    tolerance = 1e-8
  )
  expect_numeric_equal(
    integrate(
      function(z) exp(z) * dlogis(z, loc, s),
      -100,
      100,
      rel.tol = 1e-10
    )$value,
    mu,
    tolerance = 1e-8
  )
  if (s < 0.5) {
    moment <- integrate(
      function(z) exp(2 * z) * dlogis(z, loc, s),
      -100,
      100,
      rel.tol = 1e-10
    )$value
    expect_numeric_equal(
      moment - mu^2,
      log_logistic(s)$variance(mu),
      tolerance = 1e-8
    )
  }
}

# Tiny finite variance must not be rounded to zero by tan(x)/x - 1.
expect_numeric_equal(
  log_logistic(1e-9)$variance(1) / (pi * 1e-9)^2,
  1 / 3,
  tolerance = 1e-8
)
for (f in list(log_logistic(), log_logistic(0), log_logistic(-0.4))) {
  expect_true(f$n.theta == 1L)
  expect_numeric_equal(
    f$getTheta(TRUE),
    if (identical(f$ini.theta, qlogis(0.4))) 0.4 else 0.25,
    tolerance = 1e-8
  )
}
f <- log_logistic()
f$putTheta(qlogis(0.6))
expect_numeric_equal(f$getTheta(TRUE), 0.6, tolerance = 1e-8)
expect_numeric_equal(
  f$qf(0.7, 2),
  log_logistic(0.6)$qf(0.7, 2),
  tolerance = 1e-8
)
expect_error(log_logisticls()$rd(c(1, 0.2)))
expect_error(log_logisticls()$rd(cbind(1, 1)))
expect_error(f$rd(-1))
expect_error(f$putTheta(Inf))
