library("inlaws")

near <- function(x, y, tol = 1e-10) {
  stopifnot(all.equal(x, y, tolerance = tol, check.attributes = FALSE))
}
f <- von_mises()

# Independent integration of the Stan/brms density over a fixed arc.
reference <- function(q, mu, kappa, lower.tail) {
  density <- function(x) exp(-2*kappa*sin((x - mu)/2)^2) /
    (2*pi*besselI(kappa, 0, expon.scaled = TRUE))
  ends <- if (lower.tail) c(-pi, q) else c(q, pi)
  integrate(density, ends[1], ends[2], rel.tol = 1e-12, abs.tol = 1e-12)$value
}
grid <- expand.grid(q = c(-3, -1, 0.5, 2, 3.1),
                    mu = c(-3.13, -0.7, 2.3, 3.13), kappa = c(0, 1e-12, 1, 7, 200))
pars <- as.matrix(grid[c("mu", "kappa")])
for (lower in c(TRUE, FALSE)) {
  p <- mapply(reference, grid$q, grid$mu, grid$kappa, MoreArgs = list(lower.tail = lower))
  near(f$cdf(grid$q, pars, lower.tail = lower), p, 3e-12)
  near(exp(f$cdf(grid$q, pars, lower.tail = lower, logp = TRUE)), p, 3e-12)
}

mu <- cbind(c(-3.05, 0.2, 3.05, 2.7, 0, 0), c(20, 1e-12, 300, 3, 1e8, 1e308))
p <- c(0.23, 0.6, 0.98, 0.01, 0.95, 0.025)
q <- f$qf(p, mu)
near(f$cdf(q, mu), p)
near(f$qf(log(p), mu, log.p = TRUE), q)
near(f$qf(log1p(-p), mu, lower.tail = FALSE, log.p = TRUE), q)
near(q[5:6]*sqrt(mu[5:6, 2]), qnorm(p[5:6]), 1e-8)
near(f$cdf(-pi, mu), rep(0, nrow(mu)))
near(f$cdf(pi, mu), rep(1, nrow(mu)))
near(f$qf(0, mu, lower.tail = FALSE), rep(pi, nrow(mu)))
near(f$qf(0, mu), rep(-pi, nrow(mu)))
stopifnot(all(is.na(f$cdf(NA_real_, mu))), all(is.na(f$qf(NA_real_, mu))))

# At a concentrated mode near the cut, one ulp can carry substantial mass.
# The half-circle probability approaches the local normal split there.
ulp <- 2*.Machine$double.eps
seam <- c(-pi - ulp, -pi, -pi + ulp, pi - ulp, pi, pi + ulp)
pars <- cbind(seam, 1e32)
z <- c(-ulp, 0, ulp, -ulp, 0, ulp)*1e16
near(f$cdf(0, pars), pnorm(z))
for (q in c(-pi, -pi + ulp, 0, pi - ulp, pi)) {
  p <- f$cdf(q, pars)
  u <- f$cdf(q, pars, lower.tail = FALSE)
  stopifnot(all(abs(p + u - 1) <= 2*.Machine$double.eps))
}
pr <- cbind(-pi, 1e308)
stopifnot(f$cdf(0, pr) == 0.5, f$qf(0.5, pr) == 0,
          f$qf(0.25, pr) == -pi + ulp, f$qf(0.75, pr) == pi)

# Tiny tails stay usable on a log scale well beyond probability underflow.
pr <- rbind(c(0, 5000), c(0, 5000))
lp <- f$cdf(c(-1.5, 1.5), pr, lower.tail = TRUE, logp = TRUE)
stopifnot(lp[1] < log(.Machine$double.xmin), is.finite(lp[1]))
near(f$cdf(1.5, pr[1, , drop = FALSE], lower.tail = FALSE, logp = TRUE), lp[1])
near(f$qf(lp[1], pr[1, , drop = FALSE], log.p = TRUE), -1.5)

set.seed(671)
k <- 2048L
pars <- cbind(rep(c(0, pi - 0.03, -pi + 0.03), each = k), rep(c(0.1, 12, 300), each = k))
d <- f$gratia_diagnostics(pars, 1, 1, NULL, NULL)
y <- d$rd()
stopifnot(all(y >= -pi & y < pi), any(y[(k + 1):(2*k)] < 0), any(y[(k + 1):(2*k)] > 0))
pit <- matrix(d$cdf(y), k)
stopifnot(max(abs(colMeans(pit) - 0.5)) < 0.025,
          max(abs(colMeans((pit - 0.5)^2) - 1/12)) < 0.012)
for (kind in c("response", "deviance", "pearson")) {
  r <- d$diagnostic_residuals(y, kind)
  near(r, d$diagnostic_residuals(y + 2*pi, kind))
  stopifnot(all(is.finite(r)))
}
near(d$log_lik(y), pars[, 2]*cos(y - pars[, 1]) - log(2*pi*besselI(pars[, 2], 0)))

pr <- rbind(c(pi - 0.05, 4), c(0, 1e100), c(0, 0))
d <- f$gratia_diagnostics(pr, c(2, 1, 0))
y <- c(-pi + 0.05, 1e-50, 2)
near(d$diagnostic_residuals(y, "response"), c(0.1, y[2], 2))
near(d$diagnostic_residuals(y, "deviance"), c(2*sqrt(8)*sin(0.05), 1, 0))
near(d$diagnostic_residuals(y, "pearson"),
     c(sqrt(8*besselI(4, 0)/besselI(4, 1))*sin(0.1), 1, 0))
stopifnot(!d$mean_available, is.na(d$mean[3]), d$variance_available, d$variance[3] == 1)
near(d$variance[2]*1e100, 0.5)

set.seed(86)
x <- f$rd(cbind(0, rep(1e308, 512L)))*1e154
stopifnot(all(is.finite(x)), abs(mean(x)) < 0.13, abs(sd(x) - 1) < 0.13)
