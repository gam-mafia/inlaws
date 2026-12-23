diagnostic <- function(f, mu, y = NULL, eta = NULL) {
  f$gratia_diagnostics(mu, rep(1, NROW(mu)), 1, y, eta)
}

# Size one with mean one is geometric. Its survival at k is 2^(-k-1),
# doubled when the positive component excludes zero.
for (f in list(zinb(), zanb())) {
  pars <- cbind(1, 0.7, 1)
  dist <- diagnostic(f, pars, 1)
  for (k in c(60, 1100)) {
    expected <- log(0.7) - (k + 1 - f$hurdle) * log(2)
    expect_equal(dist$cdf(k, TRUE, FALSE), expected, tolerance = 1e-10)
    expect_equal(dist$cdf_left(k + 1, TRUE, FALSE), expected, tolerance = 1e-10)
  }
  expect_true(f$cdf(60, pars, logp = TRUE) < 0)
}

# Constructor factories use the same mutable parameter state as native hooks.
cases <- list(
  nbls = list(nbls(), cbind(c(0.5, 2, 4), 2)),
  cmp = list(cmp(1.2), c(0.5, 2, 4)),
  cmpls = list(cmpls(), cbind(c(0.5, 2, 4), 1.2)),
  gpoisson = list(gpoisson(2), c(0.5, 2, 4)),
  pig = list(pig(0.5), c(0.5, 2, 4)),
  pigls = list(pigls(), cbind(c(0.5, 2, 4), 0.5)),
  zinb = list(zinb(), cbind(c(0.5, 2, 4), 0.7, 2)),
  zanb = list(zanb(), cbind(c(0.5, 2, 4), 0.7, 2))
)
for (name in names(cases)) {
  z <- cases[[name]]
  f <- z[[1]]
  mu <- z[[2]]
  expect_true(is.function(f$gratia_diagnostics), info = name)
  d <- diagnostic(f, mu)
  expect_equal(
    d$cdf_left(c(0, 0.5, 2)),
    f$cdf(c(-1, 0, 1), mu),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = name
  )
  expect_equal(
    exp(d$cdf_left(c(0, 0.5, 2), TRUE, FALSE)),
    1 - f$cdf(c(-1, 0, 1), mu),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = name
  )
  clone <- unserialize(serialize(f, NULL))
  expect_equal(
    diagnostic(clone, mu)$variance,
    d$variance,
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = name
  )
  if (is.function(clone$putTheta)) {
    clone$putTheta(clone$getTheta() + 0.2)
    expect_equal(
      diagnostic(clone, mu)$variance,
      clone$variance(mu),
      tolerance = 1e-7,
      check.attributes = FALSE,
      info = name
    )
    expect_true(
      !isTRUE(all.equal(diagnostic(clone, mu)$variance, d$variance)),
      info = name
    )
  }
}

# CMP moments against a separate truncated power series and root solve.
mu <- c(0.5, 2, 4)
nu <- 1.2
k <- 0:300
reference <- lapply(mu, function(m) {
  probabilities <- function(a) {
    z <- a * k - nu * lgamma(k + 1)
    p <- exp(z - max(z))
    p / sum(p)
  }
  a <- uniroot(
    function(a) sum(k * probabilities(a)) - m,
    c(-10, 10),
    tol = 1e-12
  )$root
  p <- probabilities(a)
  c(mean = sum(k * p), variance = sum((k - m)^2 * p))
})
for (f in list(cmp(nu), cmpls())) {
  d <- diagnostic(f, if (inherits(f, "general.family")) cbind(mu, nu) else mu)
  expect_equal(
    d$mean,
    vapply(reference, `[[`, numeric(1), "mean"),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = f$family
  )
  expect_equal(
    d$variance,
    vapply(reference, `[[`, numeric(1), "variance"),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = f$family
  )
}

# Beta-binomial margins against a separate PMF, including zero trial totals.
f <- beta_binomial()
mu <- cbind(c(0.2, 0.5, 0.8), c(3, 4, 5))
trials <- c(0, 7, 12)
y <- cbind(c(0, 3, 12), trials - c(0, 3, 12))
d <- diagnostic(f, mu, y)
for (i in 1:3) {
  k <- 0:trials[i]
  a <- mu[i, 1] * mu[i, 2]
  b <- (1 - mu[i, 1]) * mu[i, 2]
  pmf <- choose(trials[i], k) * beta(k + a, trials[i] - k + b) / beta(a, b)
  q <- y[i, 1]
  expect_equal(
    d$cdf(y[, 1])[i],
    sum(pmf[k <= q]),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    d$cdf_left(y[, 1])[i],
    sum(pmf[k < q]),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    d$mean[i],
    sum(k * pmf),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = paste("row", i)
  )
  expect_equal(
    d$variance[i],
    sum((k - sum(k * pmf))^2 * pmf),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = paste("row", i)
  )
}
expect_true(all(d$qf(c(0, 0.5, 1)) <= trials))
expect_equal(
  d$cdf(c(-1, 2.5, Inf)) + d$cdf(c(-1, 2.5, Inf), lower_tail = FALSE),
  rep(1, 3),
  tolerance = 1e-7,
  check.attributes = FALSE
)

# Both count-composition diagnostics retain complementary tails near the
# binomial limit, where subtracting two log beta functions loses precision.
phi <- 1e18
d <- diagnostic(beta_binomial(), cbind(0.3, phi), cbind(30, 70))
expect_equal(
  d$cdf(30),
  pbinom(30, 100, 0.3),
  tolerance = 1e-7,
  check.attributes = FALSE
)
expect_equal(
  d$cdf(30, lower_tail = FALSE),
  pbinom(30, 100, 0.3, lower.tail = FALSE),
  tolerance = 1e-7,
  check.attributes = FALSE
)
expect_equal(
  d$qf(0.6),
  qbinom(0.6, 100, 0.3),
  tolerance = 1e-7,
  check.attributes = FALSE
)
eta <- cbind(qlogis(0.7), log(phi))
y <- cbind(30, 70)
d <- diagnostic(dirmult(), eta, y, eta)
expect_equal(
  d$cdf(y),
  matrix(pbinom(y, 100, c(0.3, 0.7)), 1),
  tolerance = 1e-7,
  check.attributes = FALSE
)
expect_equal(
  d$cdf(y, lower_tail = FALSE),
  matrix(pbinom(y, 100, c(0.3, 0.7), lower.tail = FALSE), 1),
  tolerance = 1e-7,
  check.attributes = FALSE
)

# Unknown observation processes retain intervals without guessing thresholds.
y <- structure(c(0.4, 1, 2), censor = c(-Inf, 1, Inf))
for (z in list(
  list(cgamma(0.6), rep(2, 3)),
  list(cgammals(), cbind(rep(2, 3), 0.6)),
  list(clognormal(0.5), rep(2, 3)),
  list(clognormalls(), cbind(rep(2, 3), 0.5))
)) {
  d <- diagnostic(z[[1]], z[[2]], y)
  expect_equal(
    d$bounds(y)$lower,
    c(-Inf, 1, 2),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = z[[1]]$family
  )
  expect_equal(
    d$bounds(y)$upper,
    c(0.4, 1, Inf),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = z[[1]]$family
  )
  expect_true(!d$reference_available, info = z[[1]]$family)
  expect_true(
    !diagnostic(z[[1]], z[[2]], 1:3)$reference_available,
    info = z[[1]]$family
  )
}
f <- cgamma(0.6, observe = censoring_process(0.4, 3))
f <- unserialize(serialize(f, NULL))
observed <- diagnostic(f, rep(2, 3), y)$observe(c(0.1, 1, 4))
expect_equal(observed, c(0.4, 1, 3), tolerance = 1e-7, check.attributes = FALSE)
expect_equal(
  attr(observed, "censor"),
  c(-Inf, 1, Inf),
  tolerance = 1e-7,
  check.attributes = FALSE
)
expect_error(censoring_process(c(0.1, 0.2)))

# Full endpoint moments from independently integrated beta components.
f <- ordbeta()
mu <- c(0.2, 0.5, 0.8)
th <- f$getTheta(TRUE)
p0 <- plogis(th[2] - qlogis(mu))
p1 <- plogis(qlogis(mu) - th[3])
interior <- 1 - p0 - p1
first <- second <- numeric(3)
for (i in 1:3) {
  density <- function(x) dbeta(x, mu[i] * th[1], (1 - mu[i]) * th[1])
  first[i] <- p1[i] +
    interior[i] * integrate(function(x) x * density(x), 0, 1)$value
  second[i] <- p1[i] +
    interior[i] * integrate(function(x) x^2 * density(x), 0, 1)$value
}
d <- diagnostic(f, mu)
expect_equal(d$mean, first, tolerance = 1e-7, check.attributes = FALSE)
expect_equal(
  d$variance,
  second - first^2,
  tolerance = 1e-7,
  check.attributes = FALSE
)
expect_equal(
  d$cdf_left(c(0, 0.5, 1)),
  c(0, f$cdf(0.5, mu)[2], 1 - p1[3]),
  tolerance = 1e-7,
  check.attributes = FALSE
)

# Heavy-tail moment existence is separate from CDF availability.
d <- diagnostic(gpdlss(), cbind(2, c(0.2, 0.6, 1.2)))
expect_true(!d$mean_available)
expect_true(!d$variance_available)
expect_true(is.na(d$mean[3]))
expect_true(is.infinite(d$variance[2]))
expect_equal(
  d$variance[1],
  4 / (0.8^2 * 0.6),
  tolerance = 1e-7,
  check.attributes = FALSE
)
for (f in list(log_logistic(0.6), log_logisticls())) {
  d <- diagnostic(
    f,
    if (inherits(f, "general.family")) cbind(1:3, 0.6) else 1:3
  )
  expect_true(d$continuous, info = f$family)
  expect_true(!d$variance_available, info = f$family)
  expect_true(all(is.infinite(d$variance)), info = f$family)
}

# gratia passes the direct-eta prediction to rd() for each coefficient draw.
# Keep every predictor, even when the matrix has the same width as the
# response or a row happens to be a valid composition.
for (f in list(dirichlet(), dirichlet(2), logistic_normal(2, refcat = 2),
               logistic_normal(3, refcat = 2))) {
  eta <- rbind(rep(1 / f$nlp, f$nlp), seq_len(f$nlp) / 5 - 0.5)
  pars <- f$predict(f, eta = eta)$fit
  expect_identical(pars, eta, info = f$family)
  one <- eta[1, , drop = FALSE]
  expect_identical(f$predict(f, eta = one)$fit, one, info = f$family)
}

# Multivariate means, beta margins, and joint draws on the correct response scale.
eta <- rbind(c(0.5, -0.7, log(4)), c(-0.2, 0.3, log(3)))
p <- exp(cbind(0, eta[, 1:2]))
p <- p / rowSums(p)
phi <- exp(eta[, 3])
y <- rbind(c(2, 3, 5), c(4, 0, 3))
set.seed(612)
for (f in list(dirichlet(2), dirmult(2))) {
  is_count <- f$family == "dirmult"
  d <- diagnostic(f, eta, if (is_count) y else y / rowSums(y), eta)
  total <- if (is_count) rowSums(y) else 1
  expect_equal(
    d$mean,
    p * total,
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = f$family
  )
  expect_equal(
    d$variance,
    p *
      (1 - p) *
      if (is_count) total * (total + phi) / (1 + phi) else 1 / (1 + phi),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = f$family
  )
  expect_true(!d$independent, info = f$family)
  expect_true(d$joint_available, info = f$family)
  expect_true(is.null(d$qf), info = f$family)
  draw <- d$rd()
  expect_equal(
    rowSums(draw),
    rep_len(total, 2),
    tolerance = 1e-7,
    check.attributes = FALSE,
    info = f$family
  )
  if (!is_count) {
    expect_equal(
      d$cdf(y / rowSums(y)),
      pbeta(y / rowSums(y), p * phi, (1 - p) * phi),
      tolerance = 1e-7,
      check.attributes = FALSE,
      info = f$family
    )
    expect_error(d$diagnostic_residuals(y, "deviance"), info = f$family)
  }
}

# Reconstruct all four category probabilities from a probit model.
# The latent predictor must determine moments, even with a dummy mean.
f <- cumulative_link(R = 4, link = "probit")
eta <- c(-1, 0, 1)
y <- c(1, 2, 4)
d <- diagnostic(f, rep(99, 3), y, eta)
prob <- sapply(1:4, function(k) f$cdf(k, eta) - f$cdf(k - 1, eta))
expect_equal(
  d$mean,
  as.vector(prob %*% (1:4)),
  tolerance = 1e-7,
  check.attributes = FALSE
)
expect_equal(
  d$variance,
  as.vector(prob %*% (1:4)^2) - d$mean^2,
  tolerance = 1e-7,
  check.attributes = FALSE
)
expect_equal(
  d$diagnostic_residuals(y, "response"),
  y - d$mean,
  tolerance = 1e-7,
  check.attributes = FALSE
)
expect_equal(
  d$diagnostic_residuals(y, "pearson"),
  (y - d$mean) / sqrt(d$variance),
  tolerance = 1e-7,
  check.attributes = FALSE
)

# A single observation must keep the matrix shape of a joint response draw.
d <- diagnostic(
  dirmult(2),
  eta = matrix(c(0.2, -0.4, log(3)), 1),
  mu = matrix(c(0.2, -0.4, log(3)), 1),
  y = matrix(c(0, 1, 4), 1)
)
expect_identical(dim(d$rd()), c(1L, 3L))
expect_identical(dim(d$cdf(1)), c(1L, 3L))

# Sample covariance checks the joint generator against the analytic covariance.
set.seed(735)
for (f in list(dirichlet(2), dirmult(2))) {
  pars <- matrix(c(0.2, -0.4, log(3)), 1)
  d <- diagnostic(f, pars, matrix(c(2, 3, 5), 1), pars)
  draws <- t(replicate(5000, as.numeric(d$rd())))
  p <- exp(c(0, 0.2, -0.4))
  p <- p / sum(p)
  factor <- if (f$family == "dirmult") 10 * (10 + 3) / (1 + 3) else 1 / (1 + 3)
  expected <- (diag(p) - tcrossprod(p)) * factor
  expect_equal(
    colMeans(draws),
    as.numeric(d$mean),
    tolerance = 0.06,
    check.attributes = FALSE,
    info = f$family
  )
  expect_equal(
    cov(draws),
    expected,
    tolerance = 0.08,
    check.attributes = FALSE,
    info = f$family
  )
}
