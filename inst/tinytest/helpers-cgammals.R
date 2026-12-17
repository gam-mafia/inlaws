# Simulate separate mean and dispersion smooths, then censor observations
# in four ways. Compare the observed likelihood with gamma densities and tails.

# Independent observed-data log likelihood, used below to check the original
# response measure, case weights, and NCV's censor-preserving row selection.
loglik <- function(y, eta, wt = 1) {
  if (!is.matrix(y)) {
    y <- cbind(y, y)
  }
  mu <- exp(eta[, 1])
  phi <- exp(eta[, 2])
  k <- 1 / phi
  exact <- y[, 1] == y[, 2]
  left <- y[, 2] == -Inf
  right <- y[, 2] == Inf
  interval <- !(exact | left | right)
  ans <- numeric(nrow(y))
  ans[exact] <- dgamma(
    y[exact, 1],
    k[exact],
    scale = mu[exact] * phi[exact],
    log = TRUE
  )
  ans[left] <- pgamma(
    y[left, 1],
    k[left],
    scale = mu[left] * phi[left],
    log.p = TRUE
  )
  ans[right] <- pgamma(
    y[right, 1],
    k[right],
    scale = mu[right] * phi[right],
    lower.tail = FALSE,
    log.p = TRUE
  )
  ans[interval] <- log(
    pgamma(y[interval, 2], k[interval], scale = mu[interval] * phi[interval]) -
      pgamma(y[interval, 1], k[interval], scale = mu[interval] * phi[interval])
  )
  ans * wt
}

set.seed(17)
n <- 240L
dat <- data.frame(
  x = runif(n),
  z = runif(n),
  off1 = runif(n, -0.1, 0.1),
  off2 = runif(n, -0.05, 0.05)
)
true_mu <- exp(0.4 + sin(6 * dat$x) + dat$off1)
true_phi <- exp(-1 + 0.6 * dat$z + dat$off2)
raw <- rgamma(n, shape = 1 / true_phi, scale = true_mu * true_phi)
dat$y <- raw

# All censoring types, with varying scale and offsets in both predictors.
yc <- cbind(raw, raw)
kind <- seq_len(n) %% 4L
left <- kind == 1L & raw < 1
right <- kind == 2L & raw > 2
interval <- kind == 3L
expect_true(any(left))
expect_true(any(right))
expect_true(any(interval))
yc[left, ] <- cbind(rep(1, sum(left)), rep(-Inf, sum(left)))
yc[right, ] <- cbind(rep(2, sum(right)), rep(Inf, sum(right)))
yc[interval, ] <- cbind(raw[interval] * 0.9, raw[interval] * 1.1)
dat$y <- yc
forms <- list(y ~ s(x, k = 6) + offset(off1), ~ s(z, k = 5) + offset(off2))
nei <- list(
  a = seq_len(n),
  ma = seq.int(4L, n, 4L),
  d = as.vector(apply(matrix(seq_len(n), 4L), 2L, rev)),
  md = seq.int(4L, n, 4L)
)
check_fit <- function(fit, method) {
  expect_identical(fit$method, method)
  expect_identical(fit$outer.info$conv, "full convergence")
  expect_true(all(is.finite(coef(fit))))
  expect_true(all(is.finite(fit$gcv.ubre)))
  expect_identical(dim(fitted(fit)), c(n, 2L))
  expect_true(all(fitted(fit) > 0))
  pr <- predict(fit, type = "response", se.fit = TRUE)
  lp <- predict(fit, se.fit = TRUE)
  expect_numeric_equal(pr$fit, fitted(fit), tolerance = 1e-6)
  expect_numeric_equal(pr$fit, exp(lp$fit), tolerance = 1e-6)
  expect_numeric_equal(pr$se.fit, pr$fit * lp$se.fit, tolerance = 1e-6)
  expect_numeric_equal(
    as.numeric(logLik(fit)),
    sum(loglik(yc, lp$fit)),
    tolerance = 1e-6
  )
  expect_true(all(is.finite(residuals(fit))))
  expect_true(all(is.na(residuals(fit, type = "response")[yc[, 1] != yc[, 2]])))
  expect_true(is.finite(summary(fit)$dev.expl))
}
