source("helpers-compositions.R", local = TRUE)

# In four categories the distribution of three Gaussian log ratios is
# sufficient even when all categories have additional independent noise.
# Integrate these contrasts directly, using a separate Hermite product.
H <- matrix(0, 25L, 25L)
i <- seq_len(24L)
H[cbind(i, i + 1L)] <- H[cbind(i + 1L, i)] <- sqrt(i)
h <- eigen(H, symmetric = TRUE)
index <- as.matrix(expand.grid(rep(list(seq_len(25L)), 3L)))
z <- matrix(h$values[index], ncol = 3L)
w <- apply(matrix(h$vectors[1L, ][index]^2, ncol = 3L), 1L, prod)
y <- rbind(c(a = 0, b = 6, c = 4, d = 2))
N <- sum(y)
b <- c(-0.2, 0.1, 0.5, 0.45, -0.15, 0.24, 0.36, -0.12, 0.4)
X <- matrix(1, 1L, length(b))
attr(X, "lpi") <- as.list(seq_along(b))
V <- diag(length(b)) + tcrossprod(b)
probability <- function(par, sd) {
  B <- matrix(0, 3L, 3L)
  B[lower.tri(B, diag = TRUE)] <- par[4:9]
  S <- tcrossprod(B) + diag(sd[-2L]^2) + sd[2L]^2
  r <- exp(sweep(z %*% chol(S), 2L, par[1:3], "+"))
  cbind(r[, 1L], 1, r[, 2:3]) / (1 + rowSums(r))
}
set.seed(9419)
before <- .Random.seed
for (s in list(rep(0, 4L), c(0.25, 0.15, 0.2, 0.35))) {
  f <- multinomial_logistic_normal(3L, rank = 3L, refcat = 2L, sigma = s)
  fit <- f$predict(f, X = X, beta = b, Vb = V, se = TRUE)
  p <- probability(b, s)
  m <- crossprod(w, p)
  v <- N * m * (1 - m) + N * (N - 1) * (crossprod(w, p^2) - m^2)
  expect_close(fit$fit, m, 1e-8)
  jac <- vapply(seq_along(b), function(j) {
    delta <- diag(length(b))[, j] * 1e-5
    drop(crossprod(w, probability(b + delta, s) - probability(b - delta, s))) / 2e-5
  }, numeric(4))
  expect_close(drop(fit$se.fit), sqrt(rowSums((jac %*% V) * jac)), 1e-7)
  d <- f$gratia_diagnostics(rbind(b), 1, 1, y)
  cdf <- function(q) {
    u <- pbinom(rep(as.numeric(q), each = length(w)), N, p)
    crossprod(w, matrix(u, ncol = 4L))
  }
  expect_close(d$mean, N * m, 1e-8)
  expect_close(d$variance, v, 1e-7)
  expect_close(d$cdf(y), cdf(y), 2e-7)
  expect_close(d$cdf_left(y), cdf(y - 1), 2e-7)
  expect_close(d$cdf(y, lower_tail = FALSE), 1 - cdf(y), 2e-7)
  expect_close(d$diagnostic_residuals(y, "pearson"), (y - N * m) / sqrt(v), 1e-7)
  expect_identical(before, .Random.seed)
}

# Draw all samples at once to exercise independent fresh scores across
# rows and shared effects within each composition.
rd <- getFromNamespace(".mln_rd", "inlaws")
draws <- rd(matrix(b, 20000L, length(b), byrow = TRUE), N, 1, f)
expect_true(all(rowSums(draws) == N))
expect_close(colMeans(draws), drop(d$mean), 0.025)
expect_close(apply(draws, 2L, var), drop(d$variance), 0.05)
expect_identical(dimnames(d$rd()), dimnames(y))

# The fitted log SD and all free loadings contribute to the delta method.
# Exercise non-default anchors, a custom reference and a larger count vector.
f <- multinomial_logistic_normal(5L, rank = 3L, refcat = 3L, anchors = c(4, 2, 5))
b <- c(-0.2, 0.1, 0.5, -0.3, 0.6, log(0.3),
       0.2, -0.16, 0.23, -0.05, 0.15,
       0.11, 0.3, -0.14, 0.1,
       -0.1, 0.15, 0.3)
X <- matrix(1, 1L, length(b))
attr(X, "lpi") <- as.list(seq_along(b))
a <- cos(seq_along(b))
pr <- f$predict(f, X = X, beta = b, Vb = tcrossprod(a), se = TRUE)
shift <- function(h) f$predict(f, X = X, beta = b + h * a)$fit
expect_close(pr$se.fit, abs(shift(1e-5) - shift(-1e-5)) / 2e-5, 1e-6)
expect_close(rowSums(pr$fit), 1, 1e-10)
