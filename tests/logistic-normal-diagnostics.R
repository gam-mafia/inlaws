library("inlaws")

near <- function(actual, expected, tol = 1e-6) {
  finite <- is.finite(expected)
  infinite <- is.infinite(expected)
  stopifnot(identical(dim(actual), dim(expected)),
    all(is.na(actual) == is.na(expected)),
    all(actual[infinite] == expected[infinite]),
    all(abs(actual[finite] - expected[finite]) <= tol))
}

integral <- function(fun, lower = -Inf, upper = Inf) {
  integrate(fun, lower, upper, abs.tol = 1e-11, rel.tol = 1e-10)$value
}

# A two-part composition reduces to complementary logit-normal variables.
# Use a nonfirst reference and different logit means and standard deviations.
set.seed(127)
seed <- .Random.seed
location <- c(-.4, .9, .25)
sd <- c(.35, 1.25, .75)
eta <- cbind(location, log(sd))
y <- cbind(c(.4, .3, .75), c(.6, .7, .25))
family <- logistic_normal(2L, refcat = 2L)
d <- family$gratia_diagnostics(eta * 0, NULL, 1, y, eta)
stopifnot(d$mean_available, d$variance_available, d$joint_available, d$continuous,
  !d$independent, is.null(d$qf))

means <- variances <- numeric(nrow(eta))
for (i in seq_len(nrow(eta))) {
  moment <- function(x) plogis(location[i] + sd[i] * x)
  means[i] <- integral(function(x) moment(x) * dnorm(x))
  variances[i] <- integral(function(x) (moment(x) - means[i])^2 * dnorm(x))
}
near(d$mean, cbind(means, 1 - means))
near(d$variance, cbind(variances, variances))
stopifnot(abs(d$mean[2L, 1L] - plogis(location[2L])) > .02)

wide_eta <- matrix(c(-2, log(8)), 1L)
wide <- family$gratia_diagnostics(wide_eta, 1, 1, NULL, NULL)
wide_mean <- integral(function(x) plogis(-2 + 8 * x) * dnorm(x))
wide_var <- integral(function(x) (plogis(-2 + 8 * x) - wide_mean)^2 * dnorm(x))
near(wide$mean, cbind(wide_mean, 1 - wide_mean))
near(wide$variance, cbind(wide_var, wide_var))

thresholds <- rbind(c(.3, .7), c(.1, .9), c(1 - 1e-12, 1e-12))
logit_mean <- cbind(location, -location)
probability <- pnorm(qlogis(thresholds), logit_mean, sd)
near(d$cdf(thresholds), probability, 1e-10)
near(d$cdf_left(thresholds), probability, 1e-10)
for (lower in c(TRUE, FALSE)) {
  expected <- pnorm(qlogis(thresholds), logit_mean, sd, lower.tail = lower, log.p = TRUE)
  near(d$cdf(thresholds, log_p = TRUE, lower_tail = lower), expected, 1e-10)
  near(d$cdf_left(thresholds, log_p = TRUE, lower_tail = lower), expected, 1e-10)
}
outside <- rbind(c(-Inf, Inf), c(0, 1), c(NA_real_, -1))
expected <- rbind(c(0, 1), c(0, 1), c(NA_real_, 0))
near(d$cdf(outside), expected)
near(d$cdf(outside, lower_tail = FALSE, log_p = TRUE), log1p(-expected))
near(d$cdf(.4), d$cdf(matrix(.4, 3L, 2L)))
near(d$cdf(c(.2, .4, .6)), d$cdf(cbind(c(.2, .4, .6), c(.2, .4, .6))))
near(d$cdf(as.vector(thresholds)), probability)
stopifnot(identical(.Random.seed, seed))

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
  cdf <- pnorm(x_max, lower.tail = FALSE) + integral(function(x) {
    u <- mu[1L] + sd_u * x
    v_min <- threshold + log1p(-pmin(1, exp(u - threshold)))
    dnorm(x) * pnorm(v_min, mu[2L] + slope * x, sd_v, lower.tail = FALSE)
  }, upper = x_max)
  component <- function(power, center) integral(function(x) {
    vapply(x, function(xx) {
      u <- mu[1L] + sd_u * xx
      mv <- mu[2L] + slope * xx
      dnorm(xx) * integral(function(z) {
        v <- mv + sd_v * z
        log_sum <- pmax(u, v) + log1p(exp(-abs(u - v)))
        (plogis(-log_sum) - center)^power * dnorm(z)
      })
    }, numeric(1L))
  })
  mean <- component(1L, 0)
  c(mean = mean, variance = component(2L, mean), cdf = cdf)
}

eta <- rbind(c(.5, -.55, log(.45), log(.8), .6),
             c(-.1, .35, log(.7), log(.65), -.35))
y <- rbind(c(.2, .35, .45), c(.47, .28, .25))
thresholds <- rbind(c(.25, .35, .18), c(.47, .3, .27))
family <- logistic_normal(3L, refcat = 2L)
d <- family$gratia_diagnostics(eta * 0, c(.4, 2), 1, y, eta)
reference <- array(0, c(2L, 3L, 3L))
for (i in seq_len(nrow(eta))) for (j in seq_len(ncol(y))) {
  reference[i, j, ] <- reference_margin(eta[i, ], j, thresholds[i, j])
}
near(d$mean, reference[, , 1L])
near(d$variance, reference[, , 2L])
near(rowSums(d$mean), rep(1, nrow(y)))
lower <- d$cdf(thresholds)
upper <- d$cdf(thresholds, lower_tail = FALSE)
near(lower, reference[, , 3L])
near(upper, 1 - reference[, , 3L])
near(lower + upper, matrix(1, nrow(y), ncol(y)), 1e-12)
near(d$cdf(thresholds, log_p = TRUE), log(lower), 1e-12)
near(d$cdf_left(thresholds, log_p = TRUE, lower_tail = FALSE), log(upper), 1e-12)
near(d$diagnostic_residuals(y, "response"), y - d$mean)
near(d$diagnostic_residuals(y, "pearson"), (y - d$mean) / sqrt(d$variance))
stopifnot(identical(.Random.seed, seed))

# Strong negative correlation creates a sharp CDF transition for the
# reference component. A fixed quadrature rule alone can miss it.
rho <- -.99
sharp <- c(.1, -.1, 0, 0, rho / sqrt(1 - rho^2))
sharp_dist <- family$gratia_diagnostics(matrix(sharp, 1L), NULL, 1, NULL, NULL)
sharp_q <- c(NA_real_, .24, NA_real_)
sharp_cdf <- reference_margin(sharp, 2L, sharp_q[2L])[["cdf"]]
near(sharp_dist$cdf(sharp_q)[1L, 2L], sharp_cdf)
near(sharp_dist$cdf(sharp_q, log_p = TRUE, lower_tail = FALSE)[1L, 2L],
  log1p(-sharp_cdf))
stopifnot(identical(.Random.seed, seed))

single <- family$gratia_diagnostics(eta[1L, , drop = FALSE], 1, 1,
  y[1L, , drop = FALSE], NULL)
near(single$mean, d$mean[1L, , drop = FALSE])
near(single$variance, d$variance[1L, , drop = FALSE])
near(single$cdf(thresholds[1L, ]), lower[1L, , drop = FALSE])
draw <- single$rd()
stopifnot(identical(dim(draw), c(1L, 3L)), all(draw > 0))
near(rowSums(draw), 1)

# Public gratia methods use the componentwise quantities while mgcv still
# exposes one native Pearson distance per observed composition.
if (requireNamespace("gratia", quietly = TRUE) &&
    utils::packageVersion("gratia") >= "0.12.1") {
  set.seed(397)
  dat <- data.frame(x = runif(64L))
  eta <- with(dat, cbind(sin(2 * pi * x), x, -.5, -.8, .6))
  dat$y <- family$rd(eta, NULL, 1)
  colnames(dat$y) <- c("a", "b", "c")
  fit <- gam(logistic_normal_formula(y ~ s(x, k = 5), family),
    family = logistic_normal(3L, refcat = "b"), data = dat, method = "REML")
  lp <- predict(fit, type = "link")
  fitted_distribution <- fit$family$gratia_diagnostics(lp, NULL, 1, fit$y, lp)
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 7)
  quantile <- gratia::quantile_residuals(fit, type = "quantile", seed = 7)
  near(as.matrix(pit), fitted_distribution$cdf(fit$y))
  near(as.matrix(quantile), qnorm(as.matrix(pit)))
  stopifnot(length(residuals(fit, type = "pearson")) == nrow(dat))
  for (type in c("response", "pearson", "pit", "quantile")) {
    plots <- gratia::appraise(fit, type = type, n_simulate = 3L, seed = 7)
    stopifnot(inherits(plots, "patchwork"))
  }
}
