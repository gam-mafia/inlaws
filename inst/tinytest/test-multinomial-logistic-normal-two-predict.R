source("helpers-compositions.R", local = TRUE)

# Integrate the two log-ratio errors directly. The second-category
# reference has an independent error of its own in the mixed model.
loc <- c(-0.2, 0, 0.4)
B <- rbind(c(0.65, 0), c(0, 0), c(-0.45, 0.52))
y <- rbind(c(a = 0, b = 5, c = 9))
N <- sum(y)
eta <- matrix(c(loc[-2], B[-2, 1], B[3, 2]), 1L)
axis <- seq(-9, 9, by = 0.08)
grid <- as.matrix(expand.grid(axis, axis))
w <- as.vector(outer(dnorm(axis), dnorm(axis))) * 0.08^2
set.seed(9413)
before <- .Random.seed
for (s in list(c(0, 0, 0), c(0.28, 0.37, 0.42))) {
  fam <- multinomial_logistic_normal(2L, sigma = s, rank = 2L, refcat = 2L)
  d <- fam$gratia_diagnostics(eta, 1, 1, y)
  cov <- diag(s[-2]^2) + s[2]^2 + tcrossprod(B[-2, ])
  rate <- exp(sweep(grid %*% chol(cov), 2L, loc[-2], "+"))
  p <- cbind(rate[, 1], 1, rate[, 2]) / (1 + rowSums(rate))
  m <- crossprod(w, p)
  v <- N * m * (1 - m) + N * (N - 1) * (crossprod(w, p^2) - m^2)
  cdf <- function(q) {
    value <- pbinom(rep(as.numeric(q), each = length(w)), N, p)
    crossprod(w, matrix(value, ncol = 3L))
  }
  expect_close(d$mean, N * m, 1e-8)
  expect_close(d$variance, v, 1e-7)
  expect_close(d$cdf(y), cdf(y), 2e-7)
  expect_close(d$cdf_left(y), cdf(y - 1), 2e-7)
  expect_close(d$cdf(y, lower_tail = FALSE), 1 - cdf(y), 2e-7)
  expect_close(d$diagnostic_residuals(y, "pearson"), (y - N * m) / sqrt(v), 1e-7)
  expect_identical(before, .Random.seed)
}

# Change the anchor, rotating the two columns so its loading on the
# second axis vanishes. Also change reference for the larger example.
shift <- function(B, ref) sweep(B, 2L, B[ref, ], "-")
rotate <- function(B, anchor) {
  a <- B[anchor, ] / sqrt(sum(B[anchor, ]^2))
  B %*% cbind(a, c(a[2], -a[1]))
}
for (J in c(3L, 10L)) {
  B <- cbind(0.48 * sin(seq_len(J) * 2.3), 0.38 * cos(seq_len(J) * 1.3))
  loc <- seq(-0.5, 0.6, length.out = J)
  y <- matrix(rep(3, J), 1L)
  for (s in c(0, 0.37)) {
    setup <- function(ref, anchor) {
      f <- multinomial_logistic_normal(J - 1L, rank = 2L, sigma = s, refcat = ref,
                                      anchors = anchor)
      b <- rotate(shift(B, ref), anchor[1])[-ref, ]
      eta <- matrix(c(loc[-ref] - loc[ref], b[, 1L],
                      b[-match(anchor[1], seq_len(J)[-ref]), 2L]), 1L)
      f$gratia_diagnostics(eta, 1, 1, y)
    }
    one <- setup(2L, c(1L, 3L))
    two <- setup(if (J == 3L) 2L else 1L, c(J, if (J == 3L) 1L else 2L))
    expect_close(one$mean, two$mean, 1e-8)
    expect_close(one$variance, two$variance, 1e-8)
    expect_close(one$cdf(y), two$cdf(y), 1e-8)
    expect_close(one$cdf(y) + two$cdf(y, lower_tail = FALSE), matrix(1, 1L, J), 1e-10)
  }
}

# The Jacobian includes all free loadings and excludes the structural
# zero. Perturb each coefficient separately in both a pure and mixed fit.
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
check_se(multinomial_logistic_normal(2L, rank = 2L, sigma = 0, refcat = 2L),
         as.numeric(eta))
grouped <- multinomial_logistic_normal(4L, rank = 2L, refcat = 3L, anchors = c(4, 2),
                                       dispersion = c(2, 1, 2, 1, 1))
b <- c(-0.2, 0.1, 0.5, -0.7, log(0.4), log(0.35), 0.21, 0.15, 0.52, -0.34,
       0.23, -0.37, 0.4)
check_se(grouped, b)
miss <- rbind(b, NA_real_, b)
p <- grouped$predict(grouped, eta = miss)$fit
expect_true(all(is.na(p[2, ])))
expect_close(rowSums(p[c(1, 3), ]), c(1, 1), 1e-10)

# Both latent scores are shared within a sample and fresh across samples.
# Compare the joint simulation against marginal count moments.
set.seed(924)
y <- rbind(c(4, 3, 0, 2, 5), c(3, 8, 1, 7, 4))
d <- grouped$gratia_diagnostics(rbind(b, b), 1, 1, y)
draws <- replicate(4000L, d$rd())
expect_true(all(apply(draws, c(1, 3), sum) == rowSums(y)))
expect_close(apply(draws, 1:2, mean), d$mean, 0.05)
expect_close(apply(draws, 1:2, var), d$variance, 0.09)
expect_true(abs(cor(draws[1, 1, ], draws[2, 1, ])) < 0.08)

# Large totals give sharp binomial margins when the independent errors
# are negligible. Compare the limiting CDF with the pure two-factor law.
y <- matrix(c(150, 100, 30, 220), 1L)
b <- matrix(c(-0.2, 0.4, 0.6, 0.5, -0.61, 0.3, 0.4, -0.2), 1L)
pure <- multinomial_logistic_normal(3L, sigma = 0, rank = 2L)
almost <- multinomial_logistic_normal(3L, sigma = 1e-5, rank = 2L)
expect_close(almost$gratia_diagnostics(b, 1, 1, y)$cdf(y),
             pure$gratia_diagnostics(b, 1, 1, y)$cdf(y), 1e-6)

# A null axis does not affect the predicted distribution.
one <- multinomial_logistic_normal(3L, sigma = 0, rank = 1L)
only <- b[, 1:6, drop = FALSE]
zero <- cbind(only, 0, 0)
target <- one$gratia_diagnostics(only, 1, 1, y)
check <- pure$gratia_diagnostics(zero, 1, 1, y)
expect_close(check$mean, target$mean, 1e-8)
expect_close(check$variance, target$variance, 1e-7)
expect_close(check$cdf(y), target$cdf(y), 1e-7)
