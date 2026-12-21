source("helpers-compositions.R", local = TRUE)

# For K factors and K + 1 categories we can average over K log odds
# directly, using a separate Cholesky factor and a Hermite product.
H <- matrix(0, 9L, 9L)
i <- seq_len(8L)
H[cbind(i, i + 1L)] <- H[cbind(i + 1L, i)] <- sqrt(i)
h <- eigen(H, symmetric = TRUE)
set.seed(9419)
before <- .Random.seed
for (k in 4:5) {
  index <- as.matrix(expand.grid(rep(list(seq_len(9L)), k)))
  z <- matrix(h$values[index], ncol = k)
  w <- Reduce("*", lapply(seq_len(k), function(j) h$vectors[1L, index[, j]]^2))
  s <- 0.16
  f <- multinomial_logistic_normal(k, rank = k, refcat = 2L, sigma = s)
  b <- c(seq(-0.2, 0.5, length.out = k), 0.14 * sin(seq_len(nrow(f$loading.map))))
  B <- matrix(0, k, k)
  B[lower.tri(B, diag = TRUE)] <- b[-seq_len(k)]
  V <- tcrossprod(B) + diag(s^2, k) + s^2
  r <- exp(sweep(z %*% chol(V), 2L, b[seq_len(k)], "+"))
  p <- cbind(r[, 1L], 1, r[, -1L]) / (1 + rowSums(r))
  m <- crossprod(w, p)
  y <- matrix(seq_len(k + 1L) %% 4L, 1L)
  N <- sum(y)
  v <- N * m * (1 - m) + N * (N - 1) * (crossprod(w, p^2) - m^2)
  u <- pbinom(rep(as.numeric(y), each = length(w)), N, p)
  tail <- crossprod(w, matrix(u, ncol = k + 1L))
  fit <- f$predict(f, eta = rbind(b))
  d <- f$gratia_diagnostics(rbind(b), 1, 1, y)
  expect_close(fit$fit, m, 1e-8)
  expect_close(d$mean, N * m, 1e-8)
  expect_close(d$variance, v, 1e-7)
  expect_close(d$cdf(y), tail, 1e-7)
  expect_close(d$cdf(y, lower_tail = FALSE), 1 - tail, 1e-7)
  expect_identical(before, .Random.seed)
}
expect_true(all(rowSums(d$rd()) == N))

# Differentiate both the factor axes and the independent perturbations.
# The large-response rule should be invariant to changing a column sign.
for (K in c(6L, 8L)) {
  f <- multinomial_logistic_normal(K, rank = 5L, refcat = 2L)
  j <- seq_len(nrow(f$loading.map))
  b <- c(seq(-0.2, 0.5, length.out = K), log(0.25), 0.3 * sin(1.74 * j + 0.62 * j^2))
  X <- matrix(1, 1L, length(b))
  attr(X, "lpi") <- as.list(seq_along(b))
  a <- cos(seq_along(b))
  pr <- f$predict(f, X = X, beta = b, Vb = tcrossprod(a), se = TRUE)
  shift <- function(h) f$predict(f, X = X, beta = b + h * a)$fit
  expect_close(pr$se.fit, abs(shift(1e-5) - shift(-1e-5)) / 2e-5, 1e-7)
  expect_close(rowSums(pr$fit), 1, 1e-10)
  sign <- c(rep(1, K + 1L), ifelse(f$loading.map[, 2L] == 3L, -1, 1))
  other <- f$predict(f, X = X, beta = sign * b, Vb = tcrossprod(sign * a), se = TRUE)
  expect_close(pr$fit, other$fit, 1e-10)
  expect_close(pr$se.fit, other$se.fit, 1e-10)
}

# The common variance can vanish and the fitted loading matrix can lose
# rank. A null loading gives a zero response derivative in its direction.
for (K in c(6L, 8L)) {
  f <- multinomial_logistic_normal(K, rank = 5L, sigma = 0)
  b <- c(seq(-0.2, 0.5, length.out = K), numeric(nrow(f$loading.map)))
  X <- matrix(1, 1L, length(b))
  attr(X, "lpi") <- as.list(seq_along(b))
  V <- diag(c(rep(0, K), rep(1, nrow(f$loading.map))))
  pr <- f$predict(f, X = X, beta = b, Vb = V, se = TRUE)
  rate <- exp(c(0, b[seq_len(K)]))
  expect_close(drop(pr$fit), rate / sum(rate), 1e-12)
  expect_true(all(pr$se.fit == 0))
  b[length(b)] <- 0.24
  pr <- f$predict(f, X = X, beta = b, Vb = V, se = TRUE)
  expect_true(all(is.finite(pr$se.fit)) && any(pr$se.fit > 0))
  tiny <- multinomial_logistic_normal(K, rank = 5L, sigma = 1e-8)
  near <- tiny$predict(tiny, X = X, beta = b, Vb = V, se = TRUE)
  expect_close(pr$fit, near$fit, 1e-9)
  expect_close(pr$se.fit, near$se.fit, 1e-9)
}
