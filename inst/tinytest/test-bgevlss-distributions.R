source("helpers.R", local = TRUE)

v <- function(p) -log(-log(p))

# Choose probabilities on both sides of each join. At the defaults,
# the location and spread are the median and interquartile range.
f <- bgevlss()
p <- c(
  0.0001,
  0.02,
  0.05,
  0.0500001,
  0.1,
  0.1999999,
  0.2,
  0.25,
  0.5,
  0.75,
  0.99,
  1 - 1e-10
)
mu <- cbind(2, 1.4, rep(0.15, length(p)))
q <- f$qf(p, mu)
expect_reference_equal(f$cdf(q, mu), p, tolerance = 2e-12)
expect_reference_equal(
  f$cdf(q, mu, lower.tail = FALSE),
  1 - p,
  tolerance = 2e-12
)
expect_reference_equal(f$qf(log(p), mu, log.p = TRUE), q, tolerance = 2e-12)
expect_reference_equal(
  f$qf(log1p(-p), mu, lower.tail = FALSE, log.p = TRUE),
  q,
  tolerance = 2e-12
)
expect_reference_equal(q[p == 0.5], 2, tolerance = 2e-12)
expect_reference_equal(q[p == 0.75] - q[p == 0.25], 1.4, tolerance = 2e-12)
expect_identical(f$qf(c(0, 1), mu[1:2, ]), c(-Inf, Inf))
expect_identical(f$qf(c(0, 1), mu[1:2, ], lower.tail = FALSE), c(Inf, -Inf))
expect_identical(f$cdf(c(-Inf, Inf), mu[1:2, ], log_p = TRUE), c(-Inf, 0))
expect_true(all(is.na(f$cdf(c(NA, 0), rbind(mu[1, ], c(0, NA, 0))))))
expect_true(is.nan(suppressWarnings(f$qf(-0.1, mu[1, , drop = FALSE]))))
expect_error(bgevlss(pa = 0.2, pb = 0.2))
expect_error(bgevlss(pb = 0.3))

# The extreme upper tail includes values beyond lower-CDF rounding and
# survival underflow. A very small spread also tests right-tail scaling.
lp <- c(-1e-14, -0.01, -20, -40, -200, -800, -1200)
mu_tail <- cbind(0, 1e-50, rep(0.15, length(lp)))
x <- f$qf(lp, mu_tail, log.p = TRUE, lower.tail = FALSE)
expect_true(all(is.finite(x)))
expect_reference_equal(
  f$cdf(x, mu_tail, log_p = TRUE, lower.tail = FALSE),
  lp,
  tolerance = 2e-12
)
expect_reference_equal(
  f$cdf(
    f$qf(-1200, mu[1, , drop = FALSE], log.p = TRUE),
    mu[1, , drop = FALSE],
    log_p = TRUE
  ),
  -1200,
  tolerance = 2e-12
)
expect_true(is.finite(f$cdf(
  1e+308,
  matrix(c(0, 1e-50, 0.15), 1),
  log_p = TRUE,
  lower.tail = FALSE
)))

# Reference agreement at default and custom probabilities, including points
# in both tails and the blend. evgam is optional outside these tests.
for (args in list(
  list(),
  list(pa = 0.04, pb = 0.16, alpha = 0.7, beta = 0.6)
)) {
  setting <- if (length(args)) "custom blend" else "default blend"
  f0 <- do.call(bgevlss, args)
  pars <- cbind(
    rep(2, length(p)),
    1.4,
    rep(c(0.05, 0.18, 0.4), length.out = length(p))
  )
  q0 <- f0$qf(p, pars)
  expect_reference_equal(f0$cdf(q0, pars), p, tolerance = 2e-12, info = setting)
  a <- if (length(args)) args$alpha else 0.5
  b <- if (length(args)) args$beta else 0.5
  expect_reference_equal(
    f0$qf(a, pars),
    pars[, 1],
    tolerance = 2e-12,
    info = setting
  )
  expect_reference_equal(
    f0$qf(1 - b / 2, pars) - f0$qf(b / 2, pars),
    pars[, 2],
    tolerance = 2e-12,
    info = setting
  )
  if (requireNamespace("evgam", quietly = TRUE)) {
    params <- c(
      list(location = pars[, 1], scale = pars[, 2], shape = pars[, 3]),
      args
    )
    expect_reference_equal(
      do.call(evgam::pbgev, c(list(q = q0), params)),
      p,
      tolerance = 2e-12,
      info = setting
    )
    idx <- p >= 0.02 & p <= 0.99
    ref <- do.call(
      evgam::dbgev,
      c(
        list(x = q0[idx], log = TRUE),
        lapply(params, function(z) if (length(z) > 1L) z[idx] else z)
      )
    )
    eta <- cbind(pars[idx, 1L], log(pars[idx, 2:3, drop = FALSE]))
    expect_reference_equal(
      f0$ll(q0[idx], NULL, NULL, 1, f0, eta = eta)$l0,
      ref,
      tolerance = 1e-11,
      info = setting
    )
  }
}

# At zero shape the response distribution is exactly Gumbel.
gumbel <- mu
gumbel[, 3L] <- 0
sigma <- 1.4 / (v(0.75) - v(0.25))
expect_reference_equal(
  f$qf(p, gumbel),
  2 + sigma * (v(p) - v(0.5)),
  tolerance = 2e-12
)
expect_reference_equal(
  f$cdf(q, gumbel),
  exp(-exp(-(q - 2) / sigma - v(0.5))),
  tolerance = 2e-12
)
dm <- f$gratia_diagnostics(gumbel[1, , drop = FALSE])
expect_reference_equal(
  dm$mean,
  2 + sigma * (-digamma(1) - v(0.5)),
  tolerance = 2e-12
)
expect_reference_equal(dm$variance, pi^2 / 6 * sigma^2, tolerance = 2e-12)
tiny <- gumbel
tiny[, 3L] <- 1e-12
expect_reference_equal(f$qf(p, tiny), f$qf(p, gumbel), tolerance = 2e-11)

subnormal <- gumbel[1, , drop = FALSE]
subnormal[, 3L] <- .Machine$double.xmin * 0.01
subnormal_moments <- f$gratia_diagnostics(subnormal)
expect_reference_equal(subnormal_moments$mean, dm$mean, tolerance = 2e-12)
expect_reference_equal(
  subnormal_moments$variance,
  dm$variance,
  tolerance = 2e-12
)

# Check the moments independently by integration of the density, split
# at the two joins. Use nonzero location and nonunit spread.
par <- mu[1, , drop = FALSE]
diagnostics <- f$gratia_diagnostics(par)
cuts <- c(-Inf, f$qf(0.05, par), f$qf(0.2, par), Inf)
eta <- c(2, log(1.4), log(0.15))
for (k in 0:2) {
  center <- if (k == 2L) diagnostics$mean else 0
  integral <- sum(vapply(
    1:3,
    function(i) {
      integrate(
        function(x) {
          e <- matrix(rep(eta, each = length(x)), ncol = 3L)
          (x - center)^k * exp(f$ll(x, NULL, NULL, 1, f, eta = e)$l0)
        },
        cuts[i],
        cuts[i + 1L],
        rel.tol = 1e-8
      )$value
    },
    numeric(1)
  ))
  expect_reference_equal(
    integral,
    c(1, diagnostics$mean, diagnostics$variance)[k + 1L],
    tolerance = 2e-08,
    info = paste("index", k)
  )
}
moments <- f$gratia_diagnostics(cbind(
  0,
  1,
  c(0.49, 0.5 - 1e-10, 0.5, 0.99, 1 - 1e-10, 1, 1.2)
))
expect_true(all(is.finite(moments$mean[1:5])))
expect_true(all(is.na(moments$mean[6:7])))
expect_true(all(is.finite(moments$variance[1:2])))
expect_true(all(is.infinite(moments$variance[3:7])))
expect_true(moments$variance[2] > 1e+08)
expect_true(moments$mean[5] > 1e+08)
expect_true(!moments$mean_available)
expect_true(!moments$variance_available)
expect_true(all(is.finite(moments$cdf(0))))
expect_true(all(is.finite(moments$qf(0.9))))
expect_true(all(is.na(moments$diagnostic_residuals(rep(0, 7), "pearson")[3:7])))

# Samples should reproduce the integrated moments and give uniform
# probabilities when transformed with the blended CDF.
set.seed(481)
par <- par[rep(1, 12000), , drop = FALSE]
d <- f$gratia_diagnostics(par)
r <- d$rd()
u <- d$cdf(r)
expect_true(abs(mean(r) - diagnostics$mean) < 0.04)
expect_true(abs(var(r) - diagnostics$variance) < 0.17)
expect_true(max(abs(sort(u) - ppoints(length(u)))) < 0.02)
