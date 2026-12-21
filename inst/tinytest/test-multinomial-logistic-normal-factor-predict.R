source("helpers-compositions.R", local = TRUE)

# In two categories only the combined log-ratio variance matters. Also
# check the loading derivative against coefficient perturbations below.
factor_family <- multinomial_logistic_normal(sigma = c(0.35, 0.6), rank = 1L)
equivalent <- multinomial_logistic_normal(sigma = c(0, sqrt(0.35^2 + 0.6^2 + 0.75^2)))
eta <- cbind(c(-0.4, 1.2), c(0.75, -0.75))
y <- cbind(a = c(3, 0), b = c(7, 12))
a <- factor_family$gratia_diagnostics(eta, 1, 1, y)
b <- equivalent$gratia_diagnostics(eta[, 1L], 1, 1, y)
expect_close(a$mean, b$mean, 1e-9)
expect_close(a$variance, b$variance, 1e-9)
expect_close(a$cdf(y), b$cdf(y), 1e-9)

# With a pure factor integrate the multinomial margins over one standard
# normal variate. The reference category is in the middle.
mu <- c(-0.3, 0, 0.6)
loading <- c(-0.8, 0, 0.5)
y <- rbind(c(a = 0, b = 5, c = 7))
total <- sum(y)
eta <- matrix(c(mu[-2], loading[-2]), 1L)
f <- multinomial_logistic_normal(2L, rank = 1L, refcat = 2L, sigma = 0)
set.seed(711)
before <- .Random.seed
d <- f$gratia_diagnostics(eta, 2, 1, y)
mean <- variance <- cdf <- matrix(0, 1L, 3L)
for (j in 1:3) {
  average <- function(fun) {
    integrand <- function(z) {
      p <- exp(sweep(outer(z, loading), 2L, mu, "+"))
      fun(p[, j] / rowSums(p)) * dnorm(z)
    }
    integrate(integrand, -10, 10, rel.tol = 1e-10)$value
  }
  mean[j] <- average(function(p) total * p)
  variance[j] <- average(function(p) total * p * (1 - p) + (total * p - mean[j])^2)
  cdf[j] <- average(function(p) pbinom(y[j], total, p))
}
expect_close(d$mean, mean, 1e-9)
expect_close(d$variance, variance, 1e-9)
expect_close(d$cdf(y), cdf, 1e-9)
expect_close(d$cdf(y, lower_tail = FALSE), 1 - cdf, 1e-9)
expect_identical(.Random.seed, before)
expect_equal(rowSums(d$rd()), total)

# Independently integrate the two correlated Gaussian log ratios against
# the central reference. A binomial evaluated at E[p] would miss variation.
s <- 0.5
f <- multinomial_logistic_normal(2L, rank = 1L, refcat = 2L)
eta <- matrix(c(mu[-2], log(s), loading[-2]), 1L)
d <- f$gratia_diagnostics(eta, 1, 1, y)
R <- chol(diag(rep(s^2, 2)) + s^2 + tcrossprod(loading[-2]))
average <- function(fun) {
  outer_integrand <- function(z) vapply(z, function(u) {
    inner_integrand <- function(v) {
      p <- plogis(mu[1] + R[1, 1] * u -
        log1p(exp(mu[3] + R[1, 2] * u + R[2, 2] * v)))
      fun(p) * dnorm(v)
    }
    integrate(inner_integrand, -9, 9, rel.tol = 1e-9)$value * dnorm(u)
  }, numeric(1L))
  integrate(outer_integrand, -9, 9, rel.tol = 1e-9)$value
}
m <- average(function(p) total * p)
v <- average(function(p) total * p * (1 - p) + (total * p - m)^2)
expect_close(d$mean[1L], m, 1e-7)
expect_close(d$variance[1L], v, 1e-7)
expect_close(d$cdf(y)[1L], average(function(p) (1 - p)^total), 1e-7)
expect_close(d$cdf(4)[1L], average(function(p) pbinom(4, total, p)), 1e-7)
expect_equal(d$cdf_left(0), y * 0)

# Subtracting a category's mean and loading from the others, or changing the
# factor sign, leaves the response distribution unchanged.
new_f <- multinomial_logistic_normal(2L, rank = 1L, refcat = 1L)
new_eta <- matrix(c(mu[-1] - mu[1], log(s), -(loading[-1] - loading[1])), 1L)
other <- new_f$gratia_diagnostics(new_eta, 1, 1, y)
expect_close(other$mean, d$mean, 1e-9)
expect_close(other$variance, d$variance, 1e-9)
expect_close(other$cdf(y), d$cdf(y), 1e-8)
expect_close(other$diagnostic_residuals(y, "pearson"),
             d$diagnostic_residuals(y, "pearson"), 1e-8)
zero <- f$gratia_diagnostics(matrix(c(mu[-2], log(s), 0, 0), 1L), 1, 1, y)
base <- multinomial_logistic_normal(2L, refcat = 2L)
ordinary <- base$gratia_diagnostics(matrix(c(mu[-2], log(s)), 1L), 1, 1, y)
expect_close(zero$mean, ordinary$mean, 1e-11)
expect_close(zero$cdf(y), ordinary$cdf(y), 1e-11)

# Recover the entire delta method, including the contribution of the signed
# loading estimates and their covariance with the other fitted parameters.
check_se <- function(family, b) {
  X <- matrix(1, 1L, length(b))
  attr(X, "lpi") <- as.list(seq_along(b))
  V <- diag(length(b)) + tcrossprod(b)
  fit <- family$predict(family, X = X, beta = b, Vb = V, se = TRUE)
  predict_p <- function(b) as.vector(family$predict(family, X = X, beta = b)$fit)
  jac <- vapply(seq_along(b), function(j) {
    h <- diag(length(b))[, j] * 1e-5
    (predict_p(b + h) - predict_p(b - h)) / 2e-5
  }, numeric(family$K + 1L))
  expect_close(as.vector(fit$se.fit), sqrt(rowSums((jac %*% V) * jac)), 1e-6)
}
check_se(factor_family, c(-0.4, -0.75))
check_se(f, as.numeric(eta))
check_se(f, c(mu[-2], log(s), 0, 0))
check_se(multinomial_logistic_normal(2, rank = 1, sigma = 0, refcat = 2L),
         c(mu[-2], loading[-2]))
check_se(multinomial_logistic_normal(3, rank = 1, dispersion = c(1L, 2L, 1L, 2L)),
         c(-0.1, 0.2, 0.4, log(0.5), log(0.35), -0.3, 0.7, 0.2))

# Joint simulation must use the same factor for every category of a sample.
# Opposite loadings give more variation in the contrast of these two counts.
set.seed(145)
draws <- t(replicate(4000, as.numeric(d$rd())))
expect_true(all(rowSums(draws) == total))
expect_close(colMeans(draws), as.numeric(d$mean), 0.05)
expect_close(apply(draws, 2L, var), as.numeric(d$variance), 0.09)
expect_true(cor(draws[, 1L], draws[, 3L]) < -0.6)

# Loading only one category is equivalent to increasing its independent SD.
# Exercise the integration for many categories against that separate model.
J <- 12L
family <- multinomial_logistic_normal(J - 1L, rank = 1L)
sigma <- rep(0.5, J)
sigma[5L] <- sqrt(sigma[5L]^2 + 0.65^2)
fixed <- multinomial_logistic_normal(J - 1L, sigma = sigma)
loc <- seq(-0.4, 0.8, length.out = J - 1L)
b <- numeric(J - 1L)
b[4L] <- 0.65
eta <- matrix(c(loc, log(0.5), b), 1L)
counts <- matrix(rep(2, J), 1L)
one <- family$gratia_diagnostics(eta, 1, 1, counts)
two <- fixed$gratia_diagnostics(matrix(loc, 1L), 1, 1, counts)
expect_close(one$mean, two$mean, 1e-7)
expect_close(one$variance, two$variance, 1e-7)
flipped <- matrix(c(loc, log(0.5), -b), 1L)
reverse <- family$gratia_diagnostics(flipped, 1, 1, counts)
expect_close(one$cdf(counts), reverse$cdf(counts), 1e-9)
expect_close(one$cdf(counts) + reverse$cdf(counts, lower_tail = FALSE),
             matrix(1, 1L, J), 1e-10)

# Dominant categories can round to probability one. Keep the integrated
# upper tail of the rare count and positive marginal variances.
rare <- multinomial_logistic_normal(1L, rank = 1L, sigma = 0)
margin <- rare$gratia_diagnostics(matrix(c(40, 0.4), 1L), 1, 1, cbind(0, 100))
expect_true(all(margin$variance > 0))
tail <- margin$cdf(cbind(0, 100), lower_tail = FALSE)[1L]
expect_true(tail > 0)
expect_true(abs(tail / (100 * exp(-40 + 0.4^2 / 2)) - 1) < 1e-8)

# Large totals sharpen the transition of the binomial CDF. The mixed
# model approaches the pure factor smoothly as independent noise vanishes.
y <- matrix(c(90, 160, 250), 1L)
eta <- matrix(c(-0.6, 0.4, -0.4, 0.6), 1L)
pure <- multinomial_logistic_normal(2L, rank = 1L, refcat = 3L, sigma = 0)
almost <- multinomial_logistic_normal(2L, rank = 1L, refcat = 3L, sigma = 1e-5)
expect_close(almost$gratia_diagnostics(eta, 1, 1, y)$cdf(y),
             pure$gratia_diagnostics(eta, 1, 1, y)$cdf(y), 1e-5)
