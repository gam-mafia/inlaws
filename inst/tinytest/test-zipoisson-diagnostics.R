# Enumerate the response PMF independently, including the sampling zeros.
fam <- zipoisson()
k <- 0:80
pars <- rbind(c(0.2, 0.4), c(4, 0.35), c(7, 0.65))
for (i in seq_len(nrow(pars))) {
  mu <- pars[i, , drop = FALSE]
  pmf <- (1 - mu[1L, 2L]) * dpois(k, mu[1L, 1L])
  pmf[1L] <- pmf[1L] + mu[1L, 2L]
  cdf <- cumsum(pmf)
  mean <- sum(k * pmf)
  d <- fam$gratia_diagnostics(mu, 1, 1, 0, NULL)
  expect_equal(
    d$mean,
    mean,
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    d$variance,
    sum((k - mean)^2 * pmf),
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    fam$cdf(k, mu),
    cdf,
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    d$cdf_left(k),
    c(0, head(cdf, -1L)),
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    d$cdf_left(k + 0.4, lower_tail = FALSE),
    rev(cumsum(rev(c(pmf[-1L], 0)))),
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    d$cdf(c(-Inf, -0.1, 0, 0.75, Inf)),
    c(0, 0, pmf[1L], pmf[1L], 1),
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    d$cdf(1 - 1e-9),
    pmf[1L],
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  counts <- 1:7
  p <- cdf[counts] + 0.5 * pmf[counts + 1L]
  expect_equal(
    fam$qf(p, mu),
    counts,
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    d$qf(log1p(-p), log_p = TRUE, lower_tail = FALSE),
    counts,
    tolerance = 1e-10,
    check.attributes = FALSE,
    info = paste("row", i)
  )
}

# The lower tail can be tiny even with extra zeros. The upper tail may
# remain usable on the log scale after fitted pi rounds to one or lambda to zero.
eta <- rbind(c(log(4), 40), c(log(1000), -1000), c(-900, 0), c(-500, 0))
mu <- cbind(exp(eta[, 1L]), plogis(eta[, 2L]))
d <- fam$gratia_diagnostics(mu, 1, 1, 0:3, eta)
upper <- d$cdf(c(0, 0, 0, 1), log_p = TRUE, lower_tail = FALSE)
expect_equal(
  upper,
  c(-40 + log1p(-exp(-4)), 0, -900 - log(2), -1000 - 2 * log(2)),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  d$cdf(0, log_p = TRUE)[2L],
  log(2) - 1000,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  d$mean[1L] / (4 * exp(-40)),
  1,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  d$variance[1L] / (20 * exp(-40)),
  1,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  d$qf(c(-41, -1, -2000, -1000), log_p = TRUE, lower_tail = FALSE),
  c(
    qpois(-1, 4, lower.tail = FALSE, log.p = TRUE),
    qpois(-1, 1000, lower.tail = FALSE, log.p = TRUE),
    2,
    1
  ),
  tolerance = 1e-10,
  check.attributes = FALSE
)

edge <- rbind(c(0, 0.5), c(3, 1), c(3, 0), c(NA, NA))
expect_equal(
  fam$cdf(0, edge),
  c(1, 1, exp(-3), NA),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  fam$qf(1, edge),
  c(0, 0, Inf, NA),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  fam$qf(0, edge),
  c(0, 0, 0, NA),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  fam$qf(0, edge, lower.tail = FALSE),
  c(0, 0, Inf, NA),
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  fam$rd(edge)[c(1, 2, 4)],
  c(0, 0, NA),
  tolerance = 1e-10,
  check.attributes = FALSE
)

# Finite link predictors can give overflowing means for zero-weight rows.
d <- fam$gratia_diagnostics(cbind(Inf, 1), 0, 1, 0, cbind(1000, 1000))
expect_equal(d$mean, 1, tolerance = 1e-10, check.attributes = FALSE)
expect_equal(d$variance, Inf, tolerance = 1e-10, check.attributes = FALSE)
expect_equal(
  d$cdf(2, log_p = TRUE, lower_tail = FALSE),
  -1000,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(
  d$qf(-1001, log_p = TRUE, lower_tail = FALSE),
  Inf,
  tolerance = 1e-10,
  check.attributes = FALSE
)
expect_equal(d$log_lik(0), 0, tolerance = 1e-10, check.attributes = FALSE)

# Jointly changing lambda and pi changes the sampled zero frequency and both
# moments. Prior weights do not enter the observation distribution.
set.seed(41842L)
n_draw <- 40000L
for (i in seq_len(nrow(pars))) {
  mu <- pars[rep(i, n_draw), , drop = FALSE]
  lambda <- mu[1L, 1L]
  structural <- mu[1L, 2L]
  d <- fam$gratia_diagnostics(mu, 0, 1, NULL, NULL)
  draw <- d$rd()
  expect_equal(
    mean(draw == 0),
    structural + (1 - structural) * exp(-lambda),
    tolerance = 0.025,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    mean(draw),
    (1 - structural) * lambda,
    tolerance = 0.04,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    var(draw),
    (1 - structural) * lambda * (1 + structural * lambda),
    tolerance = 0.06,
    check.attributes = FALSE,
    info = paste("row", i)
  )
}
