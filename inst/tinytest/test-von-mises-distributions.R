f <- von_mises()

# Independent integration of the Stan/brms density over a fixed arc.
reference <- function(q, mu, kappa, lower.tail) {
  density <- function(x) {
    exp(-2 * kappa * sin((x - mu) / 2)^2) /
      (2 * pi * besselI(kappa, 0, expon.scaled = TRUE))
  }
  ends <- if (lower.tail) c(-pi, q) else c(q, pi)
  integrate(density, ends[1], ends[2], rel.tol = 1e-12, abs.tol = 1e-12)$value
}
grid <- expand.grid(
  q = c(-3, -1, 0.5, 2, 3.1),
  mu = c(-3.13, -0.7, 2.3, 3.13),
  kappa = c(0, 1e-12, 1, 7, 200)
)
pars <- as.matrix(grid[c("mu", "kappa")])
for (lower in c(TRUE, FALSE)) {
  p <- mapply(
    reference,
    grid$q,
    grid$mu,
    grid$kappa,
    MoreArgs = list(lower.tail = lower)
  )
  expect_equal(
    f$cdf(grid$q, pars, lower.tail = lower),
    p,
    tolerance = 3e-12,
    check.attributes = FALSE,
    info = paste("lower", lower)
  )
  expect_equal(
    exp(f$cdf(grid$q, pars, lower.tail = lower, logp = TRUE)),
    p,
    tolerance = 3e-12,
    check.attributes = FALSE,
    info = paste("lower", lower)
  )
}

mu <- cbind(c(-3.05, 0.2, 3.05, 2.7, 0, 0), c(20, 1e-12, 300, 3, 1e8, 1e308))
p <- c(0.23, 0.6, 0.98, 0.01, 0.95, 0.025)
q <- f$qf(p, mu)
expect_equal(f$cdf(q, mu), p, tolerance = 1e-10, check.attributes = FALSE)
expect_equal(
  f$qf(log(p), mu, log.p = TRUE),
  q,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  f$qf(log1p(-p), mu, lower.tail = FALSE, log.p = TRUE),
  q,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  q[5:6] * sqrt(mu[5:6, 2]),
  qnorm(p[5:6]),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(
  f$cdf(-pi, mu),
  rep(0, nrow(mu)),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  f$cdf(pi, mu),
  rep(1, nrow(mu)),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  f$qf(0, mu, lower.tail = FALSE),
  rep(pi, nrow(mu)),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  f$qf(0, mu),
  rep(-pi, nrow(mu)),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_true(all(is.na(f$cdf(NA_real_, mu))))
expect_true(all(is.na(f$qf(NA_real_, mu))))

# At a concentrated mode near the cut, one ulp can carry substantial mass.
# The half-circle probability approaches the local normal split there.
ulp <- 2 * .Machine$double.eps
seam <- c(-pi - ulp, -pi, -pi + ulp, pi - ulp, pi, pi + ulp)
pars <- cbind(seam, 1e32)
z <- c(-ulp, 0, ulp, -ulp, 0, ulp) * 1e16
expect_equal(
  f$cdf(0, pars),
  pnorm(z),
  tolerance = 1e-10,
  check.attributes = FALSE
)
for (q in c(-pi, -pi + ulp, 0, pi - ulp, pi)) {
  p <- f$cdf(q, pars)
  u <- f$cdf(q, pars, lower.tail = FALSE)
  expect_true(
    all(abs(p + u - 1) <= 2 * .Machine$double.eps),
    info = paste("probability", q)
  )
}
pr <- cbind(-pi, 1e308)
expect_true(f$cdf(0, pr) == 0.5)
expect_true(f$qf(0.5, pr) == 0)
expect_true(f$qf(0.25, pr) == -pi + ulp)
expect_true(f$qf(0.75, pr) == pi)

# Tiny tails stay usable on a log scale well beyond probability underflow.
pr <- rbind(c(0, 5000), c(0, 5000))
lp <- f$cdf(c(-1.5, 1.5), pr, lower.tail = TRUE, logp = TRUE)
expect_true(lp[1] < log(.Machine$double.xmin))
expect_true(is.finite(lp[1]))
expect_equal(
  f$cdf(1.5, pr[1, , drop = FALSE], lower.tail = FALSE, logp = TRUE),
  lp[1],
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  f$qf(lp[1], pr[1, , drop = FALSE], log.p = TRUE),
  -1.5,
  tolerance = 1e-10,
  check.attributes = FALSE
)

# Simulate both sides of the angular cut. Adding a full turn should
# leave each residual unchanged and the PIT should be uniform.
set.seed(671)
k <- 2048L
pars <- cbind(
  rep(c(0, pi - 0.03, -pi + 0.03), each = k),
  rep(c(0.1, 12, 300), each = k)
)
d <- f$gratia_diagnostics(pars, 1, 1, NULL, NULL)
y <- d$rd()
expect_true(all(y >= -pi & y < pi))
expect_true(any(y[(k + 1):(2 * k)] < 0))
expect_true(any(y[(k + 1):(2 * k)] > 0))
pit <- matrix(d$cdf(y), k)
expect_true(max(abs(colMeans(pit) - 0.5)) < 0.025)
expect_true(max(abs(colMeans((pit - 0.5)^2) - 1 / 12)) < 0.012)
for (kind in c("response", "deviance", "pearson")) {
  r <- d$diagnostic_residuals(y, kind)
  expect_equal(
    r,
    d$diagnostic_residuals(y + 2 * pi, kind),
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = kind
  )
  expect_true(all(is.finite(r)), info = kind)
}
expect_equal(
  d$log_lik(y),
  pars[, 2] * cos(y - pars[, 1]) - log(2 * pi * besselI(pars[, 2], 0)),
  tolerance = 1e-10,
  check.attributes = FALSE
)

pr <- rbind(c(pi - 0.05, 4), c(0, 1e100), c(0, 0))
d <- f$gratia_diagnostics(pr, c(2, 1, 0))
y <- c(-pi + 0.05, 1e-50, 2)
expect_equal(
  d$diagnostic_residuals(y, "response"),
  c(0.1, y[2], 2),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  d$diagnostic_residuals(y, "deviance"),
  c(2 * sqrt(8) * sin(0.05), 1, 0),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  d$diagnostic_residuals(y, "pearson"),
  c(sqrt(8 * besselI(4, 0) / besselI(4, 1)) * sin(0.1), 1, 0),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_true(!d$mean_available)
expect_true(is.na(d$mean[3]))
expect_true(d$variance_available)
expect_true(d$variance[3] == 1)
expect_equal(
  d$variance[2] * 1e+100,
  0.5,
  tolerance = 1e-10,
  check.attributes = FALSE
)

# After rescaling, draws from a highly concentrated distribution
# approach a standard normal.
set.seed(86)
x <- f$rd(cbind(0, rep(1e308, 512L))) * 1e154
expect_true(all(is.finite(x)))
expect_true(abs(mean(x)) < 0.13)
expect_true(abs(sd(x) - 1) < 0.13)
