source("helpers-compositions.R", local = TRUE)

integral <- function(fun, lower = -Inf, upper = Inf) {
  integrate(fun, lower, upper, abs.tol = 1e-11, rel.tol = 1e-10)$value
}

# A two-part composition reduces to complementary logit-normal variables.
# Use a nonfirst reference and different logit means and standard deviations.
set.seed(127)
seed <- .Random.seed
location <- c(-0.4, 0.9, 0.25)
sd <- c(0.35, 1.25, 0.75)
eta <- cbind(location, log(sd))
y <- cbind(c(0.4, 0.3, 0.75), c(0.6, 0.7, 0.25))
family <- logistic_normal(2L, refcat = 2L)
d <- family$gratia_diagnostics(eta * 0, NULL, 1, y, eta)
expect_true(d$mean_available)
expect_true(d$variance_available)
expect_true(d$joint_available)
expect_true(d$continuous)
expect_true(!d$independent)
expect_true(is.null(d$qf))

means <- variances <- numeric(nrow(eta))
for (i in seq_len(nrow(eta))) {
  moment <- function(x) plogis(location[i] + sd[i] * x)
  means[i] <- integral(function(x) moment(x) * dnorm(x))
  variances[i] <- integral(function(x) (moment(x) - means[i])^2 * dnorm(x))
}
expect_margin_equal(d$mean, cbind(means, 1 - means))
expect_margin_equal(d$variance, cbind(variances, variances))
expect_true(abs(d$mean[2L, 1L] - plogis(location[2L])) > 0.02)

wide_eta <- matrix(c(-2, log(8)), 1L)
wide <- family$gratia_diagnostics(wide_eta, 1, 1, NULL, NULL)
wide_mean <- integral(function(x) plogis(-2 + 8 * x) * dnorm(x))
wide_var <- integral(function(x) (plogis(-2 + 8 * x) - wide_mean)^2 * dnorm(x))
expect_margin_equal(wide$mean, cbind(wide_mean, 1 - wide_mean))
expect_margin_equal(wide$variance, cbind(wide_var, wide_var))

thresholds <- rbind(c(0.3, 0.7), c(0.1, 0.9), c(1 - 1e-12, 1e-12))
logit_mean <- cbind(location, -location)
probability <- pnorm(qlogis(thresholds), logit_mean, sd)
expect_margin_equal(d$cdf(thresholds), probability, 1e-10)
expect_margin_equal(d$cdf_left(thresholds), probability, 1e-10)
for (lower in c(TRUE, FALSE)) {
  expected <- pnorm(
    qlogis(thresholds),
    logit_mean,
    sd,
    lower.tail = lower,
    log.p = TRUE
  )
  expect_margin_equal(
    d$cdf(thresholds, log_p = TRUE, lower_tail = lower),
    expected,
    1e-10,
    info = paste("lower tail", lower)
  )
  expect_margin_equal(
    d$cdf_left(thresholds, log_p = TRUE, lower_tail = lower),
    expected,
    1e-10,
    info = paste("lower tail", lower)
  )
}
outside <- rbind(c(-Inf, Inf), c(0, 1), c(NA_real_, -1))
expected <- rbind(c(0, 1), c(0, 1), c(NA_real_, 0))
expect_margin_equal(d$cdf(outside), expected)
expect_margin_equal(
  d$cdf(outside, lower_tail = FALSE, log_p = TRUE),
  log1p(-expected)
)
expect_margin_equal(d$cdf(.4), d$cdf(matrix(.4, 3L, 2L)))
expect_margin_equal(
  d$cdf(c(.2, .4, .6)),
  d$cdf(cbind(c(.2, .4, .6), c(.2, .4, .6)))
)
expect_margin_equal(d$cdf(as.vector(thresholds)), probability)
expect_identical(.Random.seed, seed)

# For a three-part composition each component is the reciprocal of
# 1 + exp(U) + exp(V), with (U, V) the other components' log-ratios to it.
# Integrate over the conditional Gaussian numerically using an independent
# contrast matrix and nested adaptive one-dimensional integration.
reference_margin <- function(eta, part, q) {
  loadings <- rbind(c(1, 0), c(0, 0), c(0, 1))
  contrasts <- sweep(loadings[-part, , drop = FALSE], 2L, loadings[part, ])
  mu <- drop(contrasts %*% eta[1:2])
  sd <- exp(eta[3:4])
  rho <- eta[5L] / sqrt(1 + eta[5L]^2)
  covariance <- outer(sd, sd) * matrix(c(1, rho, rho, 1), 2L)
  V <- contrasts %*% covariance %*% t(contrasts)
  sd_u <- sqrt(V[1L, 1L])
  slope <- V[2L, 1L] / sd_u
  sd_v <- sqrt(V[2L, 2L] - slope^2)
  threshold <- qlogis(1 - q)
  x_max <- (threshold - mu[1L]) / sd_u
  cdf <- pnorm(x_max, lower.tail = FALSE) +
    integral(
      function(x) {
        u <- mu[1L] + sd_u * x
        v_min <- threshold + log1p(-pmin(1, exp(u - threshold)))
        dnorm(x) * pnorm(v_min, mu[2L] + slope * x, sd_v, lower.tail = FALSE)
      },
      upper = x_max
    )
  component <- function(power, center) {
    integral(function(x) {
      vapply(
        x,
        function(xx) {
          u <- mu[1L] + sd_u * xx
          mv <- mu[2L] + slope * xx
          dnorm(xx) *
            integral(function(z) {
              v <- mv + sd_v * z
              log_sum <- pmax(u, v) + log1p(exp(-abs(u - v)))
              (plogis(-log_sum) - center)^power * dnorm(z)
            })
        },
        numeric(1L)
      )
    })
  }
  mean <- component(1L, 0)
  c(mean = mean, variance = component(2L, mean), cdf = cdf)
}

eta <- rbind(
  c(0.5, -0.55, log(0.45), log(0.8), 0.6),
  c(-0.1, 0.35, log(0.7), log(0.65), -0.35)
)
y <- rbind(c(0.2, 0.35, 0.45), c(0.47, 0.28, 0.25))
thresholds <- rbind(c(0.25, 0.35, 0.18), c(0.47, 0.3, 0.27))
family <- logistic_normal(3L, refcat = 2L)
d <- family$gratia_diagnostics(eta * 0, c(0.4, 2), 1, y, eta)
reference <- array(0, c(2L, 3L, 3L))
for (i in seq_len(nrow(eta))) {
  for (j in seq_len(ncol(y))) {
    reference[i, j, ] <- reference_margin(eta[i, ], j, thresholds[i, j])
  }
}
expect_margin_equal(d$mean, reference[,, 1L])
expect_margin_equal(d$variance, reference[,, 2L])
expect_margin_equal(rowSums(d$mean), rep(1, nrow(y)))
lower <- d$cdf(thresholds)
upper <- d$cdf(thresholds, lower_tail = FALSE)
expect_margin_equal(lower, reference[,, 3L])
expect_margin_equal(upper, 1 - reference[,, 3L])
expect_margin_equal(lower + upper, matrix(1, nrow(y), ncol(y)), 1e-12)
expect_margin_equal(d$cdf(thresholds, log_p = TRUE), log(lower), 1e-12)
expect_margin_equal(
  d$cdf_left(thresholds, log_p = TRUE, lower_tail = FALSE),
  log(upper),
  1e-12
)
expect_margin_equal(d$diagnostic_residuals(y, "response"), y - d$mean)
expect_margin_equal(
  d$diagnostic_residuals(y, "pearson"),
  (y - d$mean) / sqrt(d$variance)
)
expect_identical(.Random.seed, seed)

# Strong negative correlation creates a sharp CDF transition for the
# reference component. A fixed quadrature rule alone can miss it.
rho <- -0.99
sharp <- c(0.1, -0.1, 0, 0, rho / sqrt(1 - rho^2))
sharp_dist <- family$gratia_diagnostics(matrix(sharp, 1L), NULL, 1, NULL, NULL)
sharp_q <- c(NA_real_, 0.24, NA_real_)
sharp_cdf <- reference_margin(sharp, 2L, sharp_q[2L])[["cdf"]]
expect_margin_equal(sharp_dist$cdf(sharp_q)[1L, 2L], sharp_cdf)
expect_margin_equal(
  sharp_dist$cdf(sharp_q, log_p = TRUE, lower_tail = FALSE)[1L, 2L],
  log1p(-sharp_cdf)
)
expect_identical(.Random.seed, seed)

single <- family$gratia_diagnostics(
  eta[1L, , drop = FALSE],
  1,
  1,
  y[1L, , drop = FALSE],
  NULL
)
expect_margin_equal(single$mean, d$mean[1L, , drop = FALSE])
expect_margin_equal(single$variance, d$variance[1L, , drop = FALSE])
expect_margin_equal(single$cdf(thresholds[1L, ]), lower[1L, , drop = FALSE])
draw <- single$rd()
expect_identical(dim(draw), c(1L, 3L))
expect_true(all(draw > 0))
expect_margin_equal(rowSums(draw), 1)
