source("helpers-compositions.R", local = TRUE)

# In two categories the logit variance is the sum of *both* logit variances.
# Check the full count distribution independently by integrating on the real line.
family <- multinomial_logistic_normal(sigma = c(0.7, 0.9), refcat = 2L)
eta <- matrix(c(-1, 0.5, 1.4))
counts <- cbind(a = c(0, 3, 10), b = c(12, 4, 0))
total <- rowSums(counts)
wt <- c(2, 0.5, 0)
set.seed(871)
before <- .Random.seed
d <- family$gratia_diagnostics(eta, wt, 1, counts)
expected <- variance <- lower <- upper <- numeric(nrow(counts))
for (i in seq_len(nrow(counts))) {
  p <- function(z) plogis(eta[i, 1L] + sqrt(0.7^2 + 0.9^2) * z)
  average <- function(fun) {
    integrate(function(z) fun(p(z)) * dnorm(z), -Inf, Inf, rel.tol = 1e-10)$value
  }
  n <- total[i]
  expected[i] <- average(function(x) n * x)
  variance[i] <- average(function(x) n * x * (1 - x) + (n * x - expected[i])^2)
  lower[i] <- average(function(x) pbinom(counts[i, 1L] - 1, n, x))
  upper[i] <- average(function(x) pbinom(counts[i, 1L], n, x))
}
expect_margin_equal(d$mean, cbind(expected, total - expected), 1e-8)
expect_margin_equal(d$variance, cbind(variance, variance), 1e-8)
expect_margin_equal(d$cdf(counts), cbind(upper, 1 - lower), 1e-8)
expect_margin_equal(d$cdf_left(counts), cbind(lower, 1 - upper), 1e-8)
expect_margin_equal(d$cdf_left(counts + 0.5), d$cdf(counts), 1e-10)
expect_margin_equal(d$cdf(counts, log_p = TRUE, lower_tail = FALSE),
                    log(cbind(1 - upper, lower)), 1e-8)
expect_margin_equal(d$diagnostic_residuals(counts, "response"), counts - d$mean)
expect_margin_equal(d$diagnostic_residuals(counts, "pearson"),
                    sqrt(wt) * (counts - d$mean) / sqrt(d$variance))
expect_error(d$diagnostic_residuals(counts, "deviance"), "individual categories")
expect_true(!d$independent && d$joint_available && is.null(d$qf))
expect_identical(.Random.seed, before)
expect_equal(rowSums(d$rd()), total)

# Dispersion zero recovers multinomial margins. The rare count probability
# remains nonzero even when the dominant probability rounds to one.
family <- multinomial_logistic_normal(sigma = 0)
d <- family$gratia_diagnostics(40, 1, 1, cbind(0, 500))
expect_true(all(d$variance > 0))
expect_margin_equal(d$cdf_left(cbind(0, 500), log_p = TRUE),
                    matrix(c(-Inf, pbinom(0, 500, plogis(-40), lower.tail = FALSE,
                      log.p = TRUE)), 1L), 1e-8)
expect_identical(dim(d$rd()), c(1L, 2L))

# Check the full delta method against coefficient perturbations, with a
# shared coefficient, correlated estimates, an offset, and a fitted log SD.
family <- multinomial_logistic_normal(2L, refcat = 2L)
X <- cbind(1, c(0.3, 0.7), c(-0.2, 0.3), 1)
attr(X, "lpi") <- list(c(1L, 2L), c(2L, 3L), 4L)
b <- c(-0.8, 0.2, 0.5, log(0.6))
off <- list(NULL, c(0.7, -0.5), NULL)
V <- diag(4) + tcrossprod(b)
prob <- function(beta) family$predict(family, X = X, beta = beta, off = off)$fit
pr <- family$predict(family, se = TRUE, X = X, beta = b, off = off, Vb = V)
expect_close(rowSums(pr$fit), c(1, 1), 1e-10)
jac <- vapply(seq_along(b), function(j) {
  h <- diag(4)[, j] * 1e-5
  as.vector(prob(b + h) - prob(b - h)) / 2e-5
}, numeric(6))
expect_close(as.vector(pr$se.fit), sqrt(rowSums((jac %*% V) * jac)), 1e-7)

# Joint draws regenerate the latent composition as well as counting noise.
y <- cbind(a = 3, b = 4, c = 8)
eta <- matrix(c(-1, 0.8, log(0.6)), 1L)
d <- family$gratia_diagnostics(eta, 1, 1, y)
set.seed(787)
draws <- t(replicate(3000, as.numeric(d$rd())))
expect_true(all(draws >= 0 & draws == floor(draws)))
expect_true(all(rowSums(draws) == 15))
expect_close(colMeans(draws), as.numeric(d$mean), 0.05)
expect_close(apply(draws, 2L, var), as.numeric(d$variance), 0.1)
expect_identical(colnames(d$rd()), colnames(y))

# Equally common categories remain exchangeable even at larger dimensions.
family <- multinomial_logistic_normal(29, sigma = 1)
p <- family$predict(family, eta = matrix(0, 1, 29))$fit
expect_close(p, matrix(1 / 30, 1L, 30L), 1e-10)

# Sharp binomial tails for exchangeable categories should also agree.
# With one trial, a count of zero has probability 1 - E[p].
family <- multinomial_logistic_normal(3, sigma = 1)
counts <- rbind(c(125, 125, 125, 125), c(0, 0, 1, 0))
d <- family$gratia_diagnostics(matrix(0, 2, 3), 1, 1, counts)
expect_true(diff(range(d$cdf(counts)[1L, ])) < 1e-5)
expect_close(d$cdf(0)[2L, ], rep(0.75, 4L), 1e-10)
expect_close(d$cdf(counts) + d$cdf(counts, lower_tail = FALSE),
             matrix(1, 2L, 4L), 1e-10)

# Changing the reference subtracts a row constant from the mean logits.
# The category-specific variances and response order remain unchanged.
sds <- c(0.2, 0.6, 0.7)
first <- multinomial_logistic_normal(2, sigma = sds, refcat = 1L)
last <- multinomial_logistic_normal(2, sigma = sds, refcat = "c")
left <- first$gratia_diagnostics(matrix(c(0.7, -0.5), 1L), 1, 1, y)
right <- last$gratia_diagnostics(matrix(c(0.5, 1.2), 1L), 1, 1, y)
expect_close(left$mean, right$mean, 1e-10)
expect_close(left$variance, right$variance, 1e-10)
expect_close(left$cdf(y), right$cdf(y), 1e-8)

# A single formula can give two response columns when sigma is fixed.
set.seed(185)
dat <- data.frame(x = runif(50))
dat$a <- rbinom(50, 20, plogis(2 * dat$x + rnorm(50, sd = 0.7)))
dat$b <- 20 - dat$a
fit <- mgcv::gam(cbind(a, b) ~ x, data = dat, method = "REML",
  family = multinomial_logistic_normal(sigma = 0.5, refcat = "b"))
new <- dat[1:3, , drop = FALSE]
pr <- predict(fit, newdata = new, type = "response", se.fit = TRUE)
center <- multinomial_logistic_normal_center(fit, newdata = new)
expect_identical(dim(pr$fit), c(3L, 2L))
expect_identical(colnames(center), c("a", "b"))
expect_close(center[, 1L], plogis(as.numeric(predict(fit, new, type = "link"))))
expect_true(all(pr$se.fit > 0))
expect_true(max(abs(pr$fit - center)) > 1e-3)
expect_close(residuals(fit, type = "response"), fit$y - 20 * predict(fit, type = "response"))
if (requireNamespace("gratia", quietly = TRUE)) {
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 512)
  expect_identical(dim(pit), dim(fit$y))
  expect_true(all(pit >= 0 & pit <= 1))
}

# Group numbers follow the response columns, even when the reference shares
# its log SD with a non-reference category or group 2 occurs before group 1.
counts <- rbind(c(a = 0, b = 7, c = 5), c(a = 10, b = 1, c = 4))
location <- rbind(c(0.35, -0.5), c(-0.2, 0.4))
for (group in list(c(2L, 1L, 2L), 1:3)) {
  dispersion <- if (max(group) == 3L) "category" else group
  family <- multinomial_logistic_normal(2L, refcat = 3L, dispersion = dispersion)
  log_sd <- log(rbind(c(0.3, 0.7, 0.8), c(0.65, 0.2, 0.4))[, seq_len(max(group))])
  eta <- cbind(location, log_sd)
  d <- family$gratia_diagnostics(eta, c(0.5, 2), 1, counts)
  pr <- family$predict(family, eta = eta)$fit
  expect_close(d$mean, rowSums(counts) * pr, 1e-10)
  set.seed(7001)
  draw <- d$rd()
  expect_equal(rowSums(draw), rowSums(counts))
  expect_identical(dimnames(draw), dimnames(counts))
  for (i in 1:2) {
    fixed <- multinomial_logistic_normal(2L, refcat = 3L, sigma = exp(log_sd[i, group]))
    y <- counts[i, , drop = FALSE]
    m <- fixed$gratia_diagnostics(location[i, , drop = FALSE], 1, 1, y)
    expect_close(d$variance[i, ], m$variance[1L, ], 1e-9)
    expect_close(d$cdf(counts)[i, ], m$cdf(y)[1L, ], 1e-9)
    expect_close(d$cdf_left(counts)[i, ], m$cdf_left(y)[1L, ], 1e-9)
  }
  # Rebase on category a. The SD columns stay in their original order.
  other <- multinomial_logistic_normal(2L, refcat = 1L, dispersion = dispersion)
  rebased <- cbind(location[, 2L] - location[, 1L], -location[, 1L], log_sd)
  m <- other$gratia_diagnostics(rebased, 1, 1, counts)
  expect_close(m$mean, d$mean, 1e-9)
  expect_close(m$cdf(counts), d$cdf(counts), 1e-8)
  set.seed(7001)
  expect_equal(m$rd(), draw)

  # Perturb every coefficient, including each group-specific log SD.
  b <- eta[1L, ]
  X <- matrix(1, nrow(eta), length(b))
  attr(X, "lpi") <- as.list(seq_along(b))
  off <- as.list(as.data.frame(sweep(eta, 2L, b, "-")))
  V <- diag(length(b)) + tcrossprod(b)
  prob <- function(beta) family$predict(family, X = X, beta = beta, off = off)$fit
  result <- family$predict(family, se = TRUE, X = X, beta = b, off = off, Vb = V)
  expect_close(result$fit, pr, 1e-10)
  jac <- vapply(seq_along(b), function(j) {
    h <- diag(length(b))[, j] * 1e-5
    as.vector(prob(b + h) - prob(b - h)) / 2e-5
  }, numeric(length(pr)))
  expect_close(as.vector(result$se.fit), sqrt(rowSums((jac %*% V) * jac)), 1e-7)
}

# Category-specific log SDs that underflow to zero recover the multinomial.
eta <- cbind(location, -1000, -1000, -1000)
p <- exp(cbind(location, 0))
expect_close(family$predict(family, eta = eta)$fit, p / rowSums(p), 1e-10)
eta[2L, 3L] <- 1000
expect_error(family$predict(family, eta = eta), "numerical range")

# When three logits have negligible noise the remaining integration is
# effectively one dimensional. Check both tails across the whole support.
family <- multinomial_logistic_normal(3, dispersion = c(1L, 1L, 1L, 2L))
eta <- matrix(c(0, 0, 0, log(1e-6), log(0.45)), 1L)
y <- matrix(c(0, 2, 5, 1), 1L)
d <- family$gratia_diagnostics(eta, 1, 1, y)
expected <- vapply(0:8, function(q)
  integrate(function(z) pbinom(q, 8, 1 / (3 + exp(0.45 * z))) * dnorm(z),
            -Inf, Inf, rel.tol = 1e-10)$value, numeric(1L))
actual <- vapply(0:8, function(q) d$cdf(q)[1L, 1L], numeric(1L))
expect_close(actual, expected, 1e-8)
upper <- vapply(0:8, function(q) d$cdf(q, lower_tail = FALSE)[1L, 1L], numeric(1L))
expect_close(upper, 1 - expected, 1e-8)
