# Each category has a binomial marginal, with a left limit one count
# below the observed count. The joint draws retain the fixed totals.
large <- rbind(big = c(a = 2e9, b = 2e9, c = 1), small = c(0, 7, 0))
eta <- rbind(c(0, 0, log(5)), c(-1, 0, log(4)))
draw <- dirmult(2)$gratia_diagnostics(eta, 1, 1, large, eta)$rd
set.seed(113)
counts <- draw()
expect_identical(dimnames(counts), dimnames(large))
expect_equal(rowSums(counts), rowSums(large))
expect_true(all(is.finite(counts) & counts >= 0 & counts == floor(counts)))
set.seed(113)
expect_identical(draw(), counts)

family <- multinomial(2)
y <- rbind(c(0, 2, 3), c(4, 0, 5), c(0, 1, 0))
colnames(y) <- c("a", "b", "c")
total <- rowSums(y)
eta <- rbind(c(0.2, -0.4), c(-1, 1.5), c(0.7, -0.1))
p <- exp(cbind(0, eta))
p <- p / rowSums(p)
wt <- c(0.5, 2, 0)
d <- family$gratia_diagnostics(eta, wt, 1, y, eta)
expect_equal(d$mean, total * p, tolerance = 1e-8, check.attributes = FALSE)
expect_equal(
  d$variance,
  total * p * (1 - p),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_true(!d$independent)
expect_true(d$joint_available)
expect_true(is.null(d$qf))
expect_identical(colnames(d$mean), colnames(y))
for (lower in c(TRUE, FALSE)) {
  for (log_p in c(TRUE, FALSE)) {
    expect_equal(
      d$cdf(y, log_p, lower),
      pbinom(y, total, p, log.p = log_p, lower.tail = lower),
      tolerance = 1e-8,
      check.attributes = FALSE,
      info = paste("lower tail", lower)
    )
    expect_equal(
      d$cdf_left(y, log_p, lower),
      pbinom(y - 1, total, p, log.p = log_p, lower.tail = lower),
      tolerance = 1e-8,
      check.attributes = FALSE,
      info = paste("lower tail", lower)
    )
    expect_equal(
      d$cdf_left(y + 0.5, log_p, lower),
      d$cdf(y, log_p, lower),
      tolerance = 1e-8,
      check.attributes = FALSE,
      info = paste("lower tail", lower)
    )
  }
}
centered <- y - total * p
expect_equal(
  d$diagnostic_residuals(y, "response"),
  centered,
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_equal(
  d$diagnostic_residuals(y, "pearson"),
  sqrt(wt) * centered / sqrt(total * p * (1 - p)),
  tolerance = 1e-8,
  check.attributes = FALSE
)
l_fit <- dbinom(y, total, p, log = TRUE)
l_sat <- dbinom(y, total, y / total, log = TRUE)
expect_equal(
  d$diagnostic_residuals(y, "deviance"),
  sqrt(wt) * sign(centered) * sqrt(pmax(0, 2 * (l_sat - l_fit))),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_identical(rowSums(d$rd()), total)

# A near-certain category retains its binomial tails, even when its response
# probability rounds to one. A single row remains a count matrix.
rare <- multinomial()$gratia_diagnostics(matrix(40), 1, 1, cbind(0, 3e9), NULL)
reference <- pbinom(0, 3e9, plogis(-40), lower.tail = FALSE, log.p = TRUE)
expect_equal(
  rare$cdf_left(cbind(0, 3e+09), log_p = TRUE),
  matrix(c(-Inf, reference), 1),
  tolerance = 1e-8,
  check.attributes = FALSE
)
expect_true(rare$variance[1L, 2L] > 0)
expect_identical(dim(rare$rd()), c(1L, 2L))
expect_true(sum(rare$rd()) == 3e+09)

# Joint covariance and marginal PIT calibration under the generating model.
set.seed(746)
n <- 6000L
yy <- cbind(rep(3, n), 3, 6)
e <- cbind(rep(0.2, n), -0.4)
d <- family$gratia_diagnostics(e, 1, 1, yy, NULL)
draw <- d$rd()
expect_true(all(rowSums(draw) == 12))
expect_true(all(draw >= 0))
expect_true(all(draw == floor(draw)))
expect_equal(
  colMeans(draw),
  as.numeric(d$mean[1L, ]),
  tolerance = 0.03,
  check.attributes = FALSE
)
expect_equal(
  cov(draw),
  12 * (diag(p[1L, ]) - tcrossprod(p[1L, ])),
  tolerance = 0.06,
  check.attributes = FALSE
)
pit <- matrix(runif(length(draw), d$cdf_left(draw), d$cdf(draw)), n)
expect_true(max(abs(apply(pit, 2L, sort) - ppoints(n))) < 0.025)
