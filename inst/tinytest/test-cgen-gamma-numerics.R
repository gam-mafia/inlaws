source("helpers.R", local = TRUE)

evaluate <- getFromNamespace(".cgen_gamma_eval", "inlaws")
saturated <- getFromNamespace(".cgen_gamma_saturated", "inlaws")

# Every censoring type, Q=0 and both signs, differentiated through order four.
grid <- expand.grid(
  sigma = c(0.2, 0.7, 2),
  Q = c(-0.2, 0, 1e-7, 0.1, 1, 3),
  kind = 1:4
)
eta <- cbind(log(2), log(grid$sigma), log1p(grid$sigma * grid$Q))
y <- rep(c(0.3, 1.3, 4), length.out = nrow(eta))
attr(y, "censor") <- cbind(y, -Inf, Inf, y * 1.5)[cbind(
  seq_along(y),
  grid$kind
)]
r <- evaluate(y, eta, 4L)
expect_true(all(is.finite(r$ell)))
expect_numeric_equal(r$ell[, 1], evaluate(y, eta)$ell[, 1], tolerance = 1e-10)

# A fourth derivative is the slope of a third derivative. At each
# perturbation only the columns through order three are required.
for (k in 1:3) {
  eta_minus <- eta
  eta_plus <- eta_minus
  eta_plus[, k] <- eta_plus[, k] + 1e-5
  eta_minus[, k] <- eta_minus[, k] - 1e-5
  upper <- evaluate(y, eta_plus, 3L)
  lower <- evaluate(y, eta_minus, 3L)
  for (i in which(rowSums(r$powers) > 0 & r$powers[, k] > 0)) {
    p <- r$powers[i, ]
    p[k] <- p[k] - 1L
    ix <- which(rowSums(abs(sweep(upper$powers, 2, p))) == 0)
    a <- r$ell[, i] * r$powers[i, k]
    b <- (upper$ell[, ix] - lower$ell[, ix]) / 2e-5
    expect_true(
      max(abs(a - b) / (1 + abs(a))) < 5e-5,
      info = paste("k", k, "i", i)
    )
  }
}
shape <- which(rowSums(abs(sweep(r$powers, 2, c(0, 0, 1)))) == 0)
expect_true(any(abs(r$ell[grid$Q == 0 & grid$kind != 1, shape]) > 0.1))

# Independent gamma transformation / log-normal probabilities and densities.
for (i in which(abs(grid$Q) > 1e-6 | grid$Q == 0)) {
  s <- grid$sigma[i]
  Q <- grid$Q[i]
  k <- Q^-2
  a <- if (Q == 0) {
    log(2) - s^2 / 2
  } else {
    log(2) - lgamma(k + s / Q) + lgamma(k) + (s / Q) * log(k)
  }
  cdf <- function(x, lower = TRUE) {
    if (Q == 0) {
      plnorm(x, a, s, lower.tail = lower, log.p = TRUE)
    } else {
      pgamma(
        exp(log(k) + Q * (log(x) - a) / s),
        k,
        lower.tail = if (Q > 0) lower else !lower,
        log.p = TRUE
      )
    }
  }
  ref <- switch(
    grid$kind[i],
    if (Q == 0) {
      dlnorm(y[i], a, s, log = TRUE)
    } else {
      logg <- log(k) + Q * (log(y[i]) - a) / s
      dgamma(exp(logg), k, log = TRUE) + logg + log(abs(Q)) - log(s) - log(y[i])
    },
    cdf(y[i]),
    cdf(y[i], FALSE),
    {
      big <- cdf(y[i] * 1.5)
      small <- cdf(y[i])
      if (big > -log(2)) {
        big <- cdf(y[i], FALSE)
        small <- cdf(y[i] * 1.5, FALSE)
      }
      big + log(-expm1(small - big))
    }
  )
  expect_numeric_equal(
    r$ell[i, 1],
    ref,
    tolerance = 2e-9,
    info = paste("index", i)
  )
}

# Far tails remain finite on the log scale, including probabilities < exp(-800).
f <- cgen_gammalss()
for (z in c(-40, -8, 8, 40)) {
  for (lower in c(FALSE, TRUE)) {
    value <- exp(z - 0.5)
    yy <- structure(value, censor = if (lower) -Inf else Inf)
    rr <- evaluate(yy, matrix(c(0, 0, 0), 1), 4L)
    expect_numeric_equal(
      rr$ell[1, 1],
      pnorm(z, lower.tail = lower, log.p = TRUE),
      tolerance = 1e-10,
      info = paste("lower", lower)
    )
    expect_true(all(is.finite(rr$ell)), info = paste("lower", lower))
  }
}

# Narrow intervals whose probabilities disappear in ordinary CDF subtraction.
for (bound in c(0.5, 2, exp(600))) {
  upper <- bound * (1 + 1e-12)
  yy <- structure(bound, censor = upper)
  ee <- matrix(c(log(bound) + 0.5, 0, 0), 1)
  rr <- evaluate(yy, ee, 4L)
  ref <- dnorm(0, log = TRUE) + log(log1p((upper - bound) / bound))
  expect_numeric_equal(rr$ell[1, 1], ref, tolerance = 1e-10)
  expect_true(all(is.finite(rr$ell)))
}

# Zero lower bounds, full-support intervals and exact-vector equivalence.
mu <- cbind(c(1, 2, 3), 0.7, c(0.5, 1, 2))
yy <- cbind(c(0, 0, 1), c(2, Inf, 1))
rr <- evaluate(yy, log(mu), 4L)
expect_numeric_equal(
  rr$ell[1, 1],
  f$cdf(2, mu[1, , drop = FALSE], logp = TRUE),
  tolerance = 1e-5
)
expect_true(all(rr$ell[2, ] == 0))
g <- gen_gammalss()
expect_numeric_equal(
  evaluate(1:3, log(mu), 4L)$ell,
  getFromNamespace(".gen_gamma_eval", "inlaws")(1:3, log(mu), 4L)$ell,
  tolerance = 1e-5
)

# Saturated interval means agree with independent scalar maximization.
for (Q in c(-0.3, 0, 0.7, 2)) {
  s <- 0.6
  mu <- matrix(c(2, s, 1 + s * Q), 1)
  yy <- structure(0.8, censor = 3)
  sat <- saturated(yy, mu)$loglik
  opt <- optimize(
    function(u) evaluate(yy, cbind(u, log(s), log(1 + s * Q)))$ell[1, 1],
    c(-5, 5),
    maximum = TRUE,
    tol = 1e-10
  )
  expect_numeric_equal(
    sat,
    opt$objective,
    tolerance = 1e-9,
    info = paste("Q", Q)
  )
}

# Super-exponential tails narrower than one ulp of the log boundary.
for (Q in c(-2, 2)) {
  ee <- matrix(c(log(2), log(0.2), log1p(0.2 * Q)), 1)
  a <- getFromNamespace(".gen_gamma_core", "inlaws")(ee)$location[1, 1]
  bound <- exp(a + 0.2 * 35 / Q)
  yy <- structure(bound, censor = if (Q < 0) -Inf else Inf)
  rr <- evaluate(yy, ee, 4L)
  expect_true(all(is.finite(rr$ell)), info = paste("Q", Q))
  expect_numeric_equal(
    rr$ell[1, 1],
    f$cdf(bound, exp(ee), logp = TRUE, lower.tail = Q < 0),
    tolerance = 1e-10,
    info = paste("Q", Q)
  )
  for (k in 1:3) {
    eta_minus <- ee
    eta_plus <- eta_minus
    eta_plus[, k] <- eta_plus[, k] + 1e-5
    eta_minus[, k] <- eta_minus[, k] - 1e-5
    upper <- evaluate(yy, eta_plus, 3L)
    lower <- evaluate(yy, eta_minus, 3L)
    for (i in which(rowSums(rr$powers) > 0 & rr$powers[, k] > 0)) {
      p <- rr$powers[i, ]
      p[k] <- p[k] - 1L
      ix <- which(rowSums(abs(sweep(upper$powers, 2, p))) == 0)
      a <- rr$ell[, i] * rr$powers[i, k]
      b <- (upper$ell[, ix] - lower$ell[, ix]) / 2e-5
      expect_true(
        max(abs(a - b) / (1 + abs(a))) < 1e-4,
        info = paste("Q", Q, "k", k, "i", i)
      )
    }
  }
}

# Out-of-range optimizer trials are rejected without distribution errors.
bad <- evaluate(structure(1, censor = -Inf), matrix(c(-1000, 0, 0), 1))
expect_true(all(is.nan(bad$ell)))

# A unit-probability tail remains usable when its opposite log probability
# is itself beyond double-precision range.
ee <- matrix(c(log(2), log(0.03), log(0.01)), 1)
rr <- evaluate(structure(0.01, censor = Inf), ee, 4L)
expect_true(all(rr$ell == 0))
