source("helpers.R", local = TRUE)
source("helpers-clognormal.R", local = TRUE)

# Partial derivatives on the two log links -------------------------------

# Exact, left, right and interval censoring include both a very narrow
# interval and extreme tails. Check all mixed derivatives up to order four.
evaluate <- getFromNamespace(".clnormal_eval", "inlaws")
y <- cbind(
  c(0.7, 1.2, 2, 0.8, 1.4, exp(10), exp(-10)),
  c(0.7, -Inf, Inf, 1.3, 1.40001, Inf, -Inf)
)
log_mu <- c(0.1, -0.2, 0.3, 0.15, -0.3, 0, 0)
log_sigma <- log(c(0.6, 0.7, 0.8, 0.9, 1.1, 0.6, 0.6))
centre <- evaluate(y, log_mu, log_sigma, 4L, predictor = TRUE)
expect_numeric_equal(
  centre$ell[, 1], lognormal_log_likelihood(y, cbind(log_mu, log_sigma)),
  tolerance = 1e-6
)

# Convert the coefficient of each Taylor term to the corresponding partial
# derivative before differencing a lower-order term along each available axis.
partial <- function(result, i, j) {
  column <- which(result$powers[, 1] == i & result$powers[, 2] == j)
  result$ell[, column] * factorial(i) * factorial(j)
}
h <- 2e-5
mean_plus <- evaluate(y, log_mu + h, log_sigma, 4L, predictor = TRUE)
mean_minus <- evaluate(y, log_mu - h, log_sigma, 4L, predictor = TRUE)
scale_plus <- evaluate(y, log_mu, log_sigma + h, 4L, predictor = TRUE)
scale_minus <- evaluate(y, log_mu, log_sigma - h, 4L, predictor = TRUE)
for (order in 1:4) {
  for (j in 0:order) {
    i <- order - j
    label <- sprintf("partial (%d, %d)", i, j)
    if (i > 0) {
      upper <- partial(mean_plus, i - 1, j)
      lower <- partial(mean_minus, i - 1, j)
      expect_numeric_equal(
        partial(centre, i, j), (upper - lower) / (2 * h),
        tolerance = 1e-4, info = paste(label, "via log mean")
      )
    }
    if (j > 0) {
      upper <- partial(scale_plus, i, j - 1)
      lower <- partial(scale_minus, i, j - 1)
      expect_numeric_equal(
        partial(centre, i, j), (upper - lower) / (2 * h),
        tolerance = 1e-4, info = paste(label, "via log sigma")
      )
    }
  }
}

# Gradients and Hessian on the coefficient scale -------------------------

# Use a slope and intercept for log mean, plus an intercept for log sigma.
# Supply offsets to both predictors and compare the weighted likelihood
# with the direct predictor interface used for cross-validation.
family <- clognormalls()
weights <- c(1, 2, 0.5, 3, 1, 0.7, 1)
X <- cbind(1, seq(-1, 1, length.out = nrow(y)), 1)
attr(X, "lpi") <- list(1:2, 3L)
beta <- c(0.1, -0.2, log(0.8))
offsets <- list(rep(0.2, nrow(y)), seq(-0.1, 0.1, length.out = nrow(y)))
eta <- cbind(
  drop(X[, 1:2] %*% beta[1:2]) + offsets[[1]],
  beta[3] + offsets[[2]]
)
likelihood <- family$ll(
  y, X, beta, weights, family, offset = offsets, deriv = 1, ncv = TRUE
)
expect_numeric_equal(
  likelihood$l, sum(lognormal_log_likelihood(y, eta, weights)), tolerance = 1e-6
)
expect_numeric_equal(
  likelihood$l,
  family$ll(y, X, beta, weights, family, offset = offsets, eta = eta)$l,
  tolerance = 1e-6
)

# Vary one coefficient at a time to recover its score and Hessian column.
for (k in seq_along(beta)) {
  plus <- beta
  minus <- beta
  plus[k] <- plus[k] + h
  minus[k] <- minus[k] - h
  upper <- family$ll(y, X, plus, weights, family, offset = offsets, deriv = 1)
  lower <- family$ll(y, X, minus, weights, family, offset = offsets, deriv = 1)
  expect_numeric_equal(
    likelihood$lb[k], (upper$l - lower$l) / (2 * h),
    tolerance = 1e-5, info = paste("score for coefficient", k)
  )
  expect_numeric_equal(
    likelihood$lbb[, k], (upper$lb - lower$lb) / (2 * h),
    tolerance = 1e-5, info = paste("Hessian column", k)
  )
}
