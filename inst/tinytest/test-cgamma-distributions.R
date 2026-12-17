expect_close <- function(x, y, tol = 1e-10, info = NA_character_) {
  expect_equal(unname(x), unname(y), tolerance = tol, info = info)
}

# The helpers use the family's stored dispersion, not mgcv's external scale
# (which is one). Replication weights must not alter the latent distribution.
mu <- c(0.2, 1, 4)
p <- c(0.01, 0.5, 0.99)
f <- cgamma(theta = 0.4)
for (phi in c(0.4, 1.7)) {
  f$putTheta(log(phi))
  q <- qgamma(p, shape = 1 / phi, scale = mu * phi)
  expect_close(f$qf(p, mu), q)
  expect_close(
    f$qf(.5, mu, wt = c(0, 2, 8), scale = 99),
    qgamma(.5, shape = 1 / phi, scale = mu * phi)
  )
  expect_close(f$cdf(q, mu), p)
  expect_close(f$cdf(q, mu, wt = c(0, 2, 8), scale = 99, logp = TRUE), log(p))
  expect_close(f$cdf(q, mu, lower.tail = FALSE), 1 - p)
  logp <- c(-1000, -20, -1)
  upper_q <- f$qf(logp, mu, lower.tail = FALSE, log.p = TRUE)
  expect_close(f$cdf(upper_q, mu, lower.tail = FALSE, logp = TRUE), logp)
  set.seed(521)
  expected <- rgamma(length(mu), shape = 1 / phi, scale = mu * phi)
  set.seed(521)
  expect_close(f$rd(mu, wt = c(0, 2, 8), scale = 99), expected)
}
expect_close(f$cdf(c(-1, 0, Inf), mu), c(0, 0, 1))
expect_close(f$qf(c(0, 1), 1), c(0, Inf))
expect_length(f$rd(numeric()), 0L)
expect_true(is.na(f$cdf(NA_real_, 1)))
expect_true(is.na(f$qf(NA_real_, 1)))

# The usual fixing helpers must leave the supplied components in place.
expect_identical(mgcv::fix.family.rd(f)$rd, f$rd)
expect_identical(mgcv::fix.family.qf(f)$qf, f$qf)

# Distribution callbacks retain the fitted censored model's dispersion.
set.seed(76)
dat <- data.frame(x = runif(150))
y <- rgamma(150, shape = 2, scale = exp(0.2 + dat$x) / 2)
dat$yc <- cbind(y, y)
censored <- y < 0.5
dat$yc[censored, 1] <- 0.5
dat$yc[censored, 2] <- -Inf
fit <- mgcv::gam(
  yc ~ s(x, k = 6),
  data = dat,
  family = cgamma(),
  method = "REML"
)
phi <- fit$family$getTheta(TRUE)
mu <- fitted(fit)
expect_close(
  fit$family$qf(.5, mu, fit$prior.weights, fit$sig2),
  qgamma(.5, 1 / phi, scale = mu * phi)
)
set.seed(901)
expected <- replicate(3, rgamma(length(mu), 1 / phi, scale = mu * phi))
set.seed(901)
expect_close(replicate(3, fit$family$rd(mu)), expected)
set.seed(902)
expected <- replicate(3, qgamma(runif(length(mu)), 1 / phi, scale = mu * phi))
set.seed(902)
expect_close(replicate(3, fit$family$qf(runif(length(mu)), mu)), expected)
probs <- c(0.05, 0.5, 0.95)
expect_close(
  sapply(probs, function(p) fit$family$qf(p, mu)),
  sapply(probs, function(p) qgamma(p, 1 / phi, scale = mu * phi))
)
nd <- data.frame(x = c(0.1, 0.5, 0.9))
new_mu <- predict(fit, nd, type = "response")
expect_close(
  sapply(probs, function(p) fit$family$qf(p, new_mu)),
  sapply(probs, function(p) qgamma(p, 1 / phi, scale = new_mu * phi))
)

# Fitted family state must survive serialization without reverting to the
# starting dispersion or depending on an external model object.
restored <- unserialize(serialize(fit$family, NULL))
expect_close(restored$cdf(y, mu), pgamma(y, 1 / phi, scale = mu * phi))

# A censored PIT randomizes over its probability interval, rather than treating
# the supplied censoring limit as an exact observation. Its inverse stays in

# the corresponding response interval (left, right, finite, and exact).
lo <- c(0, 3, 0.7, 1)
hi <- c(0.5, Inf, 1.4, 1)
m <- rep(1, 4)
prob_lo <- fit$family$cdf(lo, m)
prob_hi <- fit$family$cdf(hi, m)
u <- prob_lo + c(0.2, 0.4, 0.6, 0.8) * (prob_hi - prob_lo)
y_draw <- fit$family$qf(u, m)

# CDF/quantile inversion can round to either side of an exact observation.
exact <- lo == hi
expect_true(all(y_draw[!exact] >= lo[!exact]))
expect_true(all(y_draw[!exact] <= hi[!exact]))
expect_true(all(is.finite(qnorm(u))))
expect_close(y_draw[exact], lo[exact])
