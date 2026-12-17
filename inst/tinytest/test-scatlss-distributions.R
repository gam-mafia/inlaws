source("helpers.R", local = TRUE)

f <- scatlss()
mu <- cbind(c(-2, 0, 3), c(0.2, 1, 4), c(3.1, 8, 1e8))
q <- c(-3, 0.2, 8)
for (tail in c(FALSE, TRUE)) {
  for (logp in c(FALSE, TRUE)) {
    expect_numeric_equal(
      f$cdf(q, mu, lower.tail = tail, logp = logp),
      pt((q - mu[, 1]) / mu[, 2], mu[, 3], lower.tail = tail, log.p = logp),
      tolerance = 1e-7,
      info = paste("tail", tail, "logp", logp)
    )
    p <- c(0.01, 0.4, 0.999)
    if (logp) {
      p <- log(p)
    }
    expect_numeric_equal(
      f$qf(p, mu, lower.tail = tail, log.p = logp),
      mu[, 1] + mu[, 2] * qt(p, mu[, 3], lower.tail = tail, log.p = logp),
      tolerance = 1e-7,
      info = paste("tail", tail, "logp", logp)
    )
    expect_numeric_equal(
      f$cdf(
        f$qf(p, mu, lower.tail = tail, log.p = logp),
        mu,
        lower.tail = tail,
        logp = logp
      ),
      p,
      tolerance = 1e-7,
      info = paste("tail", tail, "logp", logp)
    )
  }
}
expect_numeric_equal(f$qf(c(0, 0.5, 1), mu), c(-Inf, 0, Inf), tolerance = 1e-7)
expect_numeric_equal(f$cdf(c(-Inf, NA, Inf), mu), c(0, NA, 1), tolerance = 1e-7)
expect_numeric_equal(f$cdf(0, mu), f$cdf(rep(0, 3), mu), tolerance = 1e-7)
p <- mu
p[2, 2] <- NA
expect_true(is.na(f$cdf(0, p)[2]))
expect_true(is.na(f$qf(0.5, p)[2]))

# Simulation uses the requested Student-t law, ignoring likelihood weights.
set.seed(88)
a <- f$rd(mu)
set.seed(88)
expect_numeric_equal(a, mu[, 1] + mu[, 2] * rt(3, mu[, 3]), tolerance = 1e-7)
set.seed(88)
expect_numeric_equal(a, f$rd(mu, wt = 100, scale = 10), tolerance = 1e-7)
set.seed(97)
many <- matrix(rep(c(1.2, 0.7, 9), each = 100000), ncol = 3)
y <- f$rd(many)
expect_numeric_equal(mean(y), 1.2, tolerance = 0.01)
expect_numeric_equal(var(y), 0.7^2 * 9 / 7, tolerance = 0.02)
d <- f$gratia_diagnostics(mu, rep(1, 3), 1, q, NULL)
expect_numeric_equal(d$mean, mu[, 1], tolerance = 1e-7)
expect_numeric_equal(
  d$variance,
  mu[, 2]^2 * mu[, 3] / (mu[, 3] - 2),
  tolerance = 1e-7
)
expect_true(isTRUE(d$continuous))

# The diagnostics factory binds moments. Probability/sampler hooks remain native.
clone <- unserialize(serialize(f, NULL))
expect_numeric_equal(clone$cdf(q, mu), f$cdf(q, mu), tolerance = 1e-7)
expect_numeric_equal(
  clone$gratia_diagnostics(mu, 1, 1, q, NULL)$variance,
  d$variance,
  tolerance = 1e-7
)
for (bound in list(2, -1, Inf, NA_real_, numeric(), c(3, 4), "3")) {
  expect_error(scatlss(bound))
}
for (pars in list(
  cbind(0, 0, 4),
  cbind(Inf, 1, 4),
  cbind(0, 1, 2),
  matrix(1, 2, 2)
)) {
  expect_error(f$cdf(0, pars))
}
expect_error(f$cdf(1:2, mu))
expect_error(f$qf(1:2, mu))

# Deviances retain close-to-location residuals, even when z^2/nu underflows.
for (nu in c(4, 1e8, 1e308)) {
  z <- c(-1e-9, 1e-9, 1e-8, 1e-6)
  # Independent local-curvature expansion; its relative remainder is
  # bounded by z^2/(2*nu), below 1.3e-13 on this grid.
  expected <- (1 + 1 / nu) * z^2
  actual <- f$dev.resids(z, cbind(rep(0, length(z)), 1, nu), 1)
  expect_numeric_equal(
    actual / expected,
    rep(1, length(z)),
    tolerance = 1e-12,
    info = paste("nu", nu)
  )
}

# Huge but finite residuals need no representable squared residual.
expect_numeric_equal(
  f$dev.resids(1e+160, matrix(c(0, 1, 4), 1), 1),
  2 * (dt(0, 4, log = TRUE) - dt(1e+160, 4, log = TRUE)),
  tolerance = 1e-12
)

# A finite shifted-log component must not produce infinite reported df.
big <- scatlss(1e308)
X <- matrix(1, 1, 3)
attr(X, "lpi") <- list(1L, 2L, 3L)
trial <- big$ll(0, X, c(0, 0, log(1e308)), 1, big, deriv = 0)
expect_identical(trial$l, -Inf)
