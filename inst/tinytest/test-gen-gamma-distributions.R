source("helpers.R", local = TRUE)

f <- gen_gammalss()
p <- c(0, 1e-12, 0.001, 0.1, 0.5, 0.9, 0.999, 1 - 1e-12, 1)
for (Q in c(-1.5, -0.5, -1e-8, 0, 1e-8, 1e-5, 1e-4, 0.5, 1, 4)) {
  mu <- cbind(rep(2, length(p)), 0.5, 1 + 0.5 * Q)
  for (tail in c(FALSE, TRUE)) {
    for (logp in c(FALSE, TRUE)) {
      prob <- if (logp) log(p) else p
      q <- f$qf(prob, mu, lower.tail = tail, log.p = logp)
      expect_numeric_equal(
        f$cdf(q, mu, lower.tail = tail),
        p,
        tolerance = 1e-9,
        info = paste("Q", Q, "tail", tail, "logp", logp)
      )
      lp <- f$cdf(q, mu, lower.tail = tail, logp = TRUE)
      expect_numeric_equal(
        lp[is.finite(log(p))],
        log(p)[is.finite(log(p))],
        tolerance = 1e-7,
        info = paste("Q", Q, "tail", tail, "logp", logp)
      )
      expect_true(
        q[if (tail) 1L else length(p)] == 0,
        info = paste("Q", Q, "tail", tail, "logp", logp)
      )
      expect_true(
        q[if (tail) length(p) else 1L] == Inf,
        info = paste("Q", Q, "tail", tail, "logp", logp)
      )
    }
  }
  expect_numeric_equal(
    f$cdf(c(-Inf, -1, 0, rep(Inf, length(p) - 3)), mu),
    c(0, 0, 0, rep(1, length(p) - 3)),
    tolerance = 1e-9,
    info = paste("Q", Q)
  )
}

# A tiny gamma quantile can underflow although Y remains representable.
mu <- cbind(rep(1, 3), 1, 101)
q <- f$qf(c(0.1, 0.5, 0.9), mu)
expect_true(all(q > 0))
expect_numeric_equal(f$cdf(q, mu), c(0.1, 0.5, 0.9), tolerance = 1e-10)
q <- c(0.001, 0.2, 1, 3, 20)
n <- length(q)
m <- 2
s <- 0.5

# Named submodels: lognormal, gamma, Weibull and exponential.
mu <- cbind(rep(m, n), s, 1)
expect_numeric_equal(
  f$cdf(q, mu),
  plnorm(q, log(m) - s^2 / 2, s),
  tolerance = 1e-9
)
expect_numeric_equal(
  f$qf(0.9, mu),
  qlnorm(rep(0.9, n), log(m) - s^2 / 2, s),
  tolerance = 1e-9
)
mu[, 3] <- 1 + s^2
expect_numeric_equal(
  f$cdf(q, mu),
  pgamma(q, shape = 1 / s^2, scale = m * s^2),
  tolerance = 1e-9
)
mu[, 3] <- 1 + s
expect_numeric_equal(
  f$cdf(q, mu),
  pweibull(q, shape = 1 / s, scale = m / gamma(1 + s)),
  tolerance = 1e-9
)
mu <- cbind(rep(m, n), 1, 2)
expect_numeric_equal(f$cdf(q, mu), pexp(q, rate = 1 / m), tolerance = 1e-9)

# Moments and PIT provide independent checks on joint callback conventions.
variance <- getFromNamespace(".gen_gamma_variance", "inlaws")
expect_numeric_equal(
  variance(cbind(m, s, 1)),
  m^2 * expm1(s^2),
  tolerance = 1e-9
)
expect_numeric_equal(
  variance(cbind(m, s, 1 + s^2)),
  m^2 * s^2,
  tolerance = 1e-9
)
set.seed(62)
for (Q in c(-0.3, 0, 0.5, 1, 4)) {
  pars <- cbind(rep(m, 20000), 0.4, 1 + 0.4 * Q)
  y <- f$rd(pars)
  expect_length(y, nrow(pars), info = paste("Q", Q))
  expect_true(all(is.finite(y)), info = paste("Q", Q))
  expect_true(all(y > 0), info = paste("Q", Q))
  expect_numeric_equal(mean(y), m, tolerance = 0.03, info = paste("Q", Q))
  expect_numeric_equal(
    var(y),
    variance(pars[1, , drop = FALSE]),
    tolerance = 0.07,
    info = paste("Q", Q)
  )
  expect_numeric_equal(
    mean(f$cdf(y, pars)),
    0.5,
    tolerance = 0.01,
    info = paste("Q", Q)
  )
}
d <- f$gratia_diagnostics(
  cbind(c(1, 2, 3), 0.5, c(0.3, 0.5, 1)),
  1,
  1,
  NULL,
  NULL
)
expect_numeric_equal(d$mean, 1:3, tolerance = 1e-9)
expect_true(d$continuous)
expect_true(!d$variance_available)
expect_true(all(is.infinite(d$variance[1:2])))
expect_numeric_equal(d$variance[3], 9 * expm1(0.25), tolerance = 1e-9)
clone <- unserialize(serialize(f, NULL))
expect_numeric_equal(clone$cdf(q, mu), f$cdf(q, mu), tolerance = 1e-9)
mu[1, 1] <- NA
expect_true(is.na(f$cdf(q, mu)[1]))
expect_true(is.na(f$qf(0.5, mu)[1]))
expect_true(is.na(f$rd(mu)[1]))
for (bad in list(
  c(1, 1, 1),
  matrix(1, 2, 2),
  cbind(1, 0, 1),
  cbind(1, 1, -1),
  cbind(Inf, 1, 1)
)) {
  expect_error(f$cdf(1, bad))
}
expect_error(f$qf(c(0.1, 0.2), matrix(1, 3, 3)))
expect_error(gen_gammalss(list("log", "identity", "log")))
expect_true(all(is.nan(suppressWarnings(f$qf(-0.1, cbind(1, 0.5, 1))))))
for (r in c(0.8, 1, 1.5)) {
  expect_true(is.nan(suppressWarnings(f$qf(-0.1, cbind(1, 0.5, r)))))
}
