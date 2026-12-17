# Exact observations repeat the same endpoint. An infinite second column
# indicates the direction of censoring, while a finite interval reports
# that the observation lies between its two endpoints.
censor_lognormal <- function(y, upper = 2) {
  kind <- seq_along(y) %% 4L
  left <- kind == 1L & y < 1
  right <- kind == 2L & y > upper
  interval <- kind == 3L
  expect_true(any(left), info = "left censoring")
  expect_true(any(right), info = "right censoring")
  expect_true(any(interval), info = "interval censoring")
  expect_true(any(kind == 0L), info = "exact observations")

  response <- cbind(y, y)
  response[left, 1] <- 1
  response[left, 2] <- -Inf
  response[right, 1] <- upper
  response[right, 2] <- Inf
  response[interval, ] <- cbind(0.9 * y[interval], 1.1 * y[interval])
  response
}

# Compute the observed-data log likelihood independently using base R.
# The location on the log scale is log(E[Y]) - sigma^2 / 2. Exact data
# contribute a density on the original scale, censored data a probability.
lognormal_log_likelihood <- function(y, eta, weights = 1) {
  sigma <- exp(eta[, 2])
  location <- eta[, 1] - sigma^2 / 2
  exact <- y[, 1] == y[, 2]
  left <- y[, 2] == -Inf
  right <- y[, 2] == Inf
  interval <- !(exact | left | right)
  value <- numeric(nrow(y))
  value[exact] <- dlnorm(
    y[exact, 1], location[exact], sigma[exact], log = TRUE
  )
  value[left] <- plnorm(
    y[left, 1], location[left], sigma[left], log.p = TRUE
  )
  value[right] <- plnorm(
    y[right, 1], location[right], sigma[right],
    lower.tail = FALSE, log.p = TRUE
  )
  value[interval] <- log(
    plnorm(y[interval, 2], location[interval], sigma[interval]) -
      plnorm(y[interval, 1], location[interval], sigma[interval])
  )
  weights * value
}

# A single SD of log(Y) applies to all rows in the extended family. Retain
# the uncensored observations for comparisons with Gaussian regression.
clognormal_data <- function() {
  set.seed(92)
  n <- 220L
  dat <- data.frame(x = runif(n), off = runif(n, -0.1, 0.1))
  dat$raw <- rlnorm(n, 0.2 + sin(6 * dat$x) + dat$off, 0.5)
  dat$y <- censor_lognormal(dat$raw)
  dat
}

# Give each predictor a different covariate and offset in the two-parameter
# family. The data-generating sigma now varies between observations.
clognormalls_data <- function() {
  set.seed(17)
  n <- 240L
  dat <- data.frame(
    x = runif(n),
    z = runif(n),
    off1 = runif(n, -0.1, 0.1),
    off2 = runif(n, -0.05, 0.05)
  )
  mu <- exp(0.4 + sin(6 * dat$x) + dat$off1)
  sigma <- exp(-1 + 0.6 * dat$z + dat$off2)
  dat$raw <- rlnorm(n, log(mu) - sigma^2 / 2, sigma)
  dat$y <- censor_lognormal(dat$raw)
  dat
}

clognormalls_model <- list(
  y ~ s(x, k = 6) + offset(off1),
  ~ s(z, k = 5) + offset(off2)
)

# Delete groups of four and reverse the prediction order within each
# group. The response and its censoring bounds must travel together.
clognormalls_neighbours <- function(n) {
  rows <- seq_len(n)
  ends <- seq.int(4L, n, by = 4L)
  predictions <- as.vector(apply(matrix(rows, nrow = 4L), 2L, rev))
  list(a = rows, ma = ends, d = predictions, md = ends)
}

check_clognormalls_fit <- function(fit, y, method, label) {
  expect_identical(fit$method, method, info = label)
  expect_identical(fit$outer.info$conv, "full convergence", info = label)
  expect_true(all(is.finite(coef(fit))), info = label)
  expect_true(all(is.finite(fit$gcv.ubre)), info = label)
  expect_identical(dim(fitted(fit)), c(nrow(y), 2L), info = label)
  expect_true(all(fitted(fit) > 0), info = label)

  # Each inverse link is exp(), so the delta method multiplies each
  # standard error on the link scale by the fitted parameter.
  response <- predict(fit, type = "response", se.fit = TRUE)
  link <- predict(fit, type = "link", se.fit = TRUE)
  expect_numeric_equal(
    response$fit, fitted(fit), tolerance = 1e-6, info = label
  )
  expect_numeric_equal(
    response$fit, exp(link$fit), tolerance = 1e-6, info = label
  )
  expect_numeric_equal(
    response$se.fit, response$fit * link$se.fit, tolerance = 1e-6, info = label
  )
  expect_numeric_equal(
    logLik(fit), sum(lognormal_log_likelihood(y, link$fit)),
    tolerance = 1e-6, info = label
  )

  # Censored rows have finite deviance residuals but no observed value
  # from which to subtract a fitted mean for a response residual.
  censored <- y[, 1] != y[, 2]
  expect_true(all(is.finite(residuals(fit))), info = label)
  expect_true(all(is.na(residuals(fit, "response")[censored])), info = label)
  expect_true(is.finite(summary(fit)$dev.expl), info = label)
}
