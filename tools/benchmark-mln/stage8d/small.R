high_data <- function(r, n = 30L, seed = 8121L, N = 600L) {
  set.seed(seed + r)
  d <- data.frame(x = sample(seq(0, 1, length.out = n)))
  B <- 0.4 * diag(r)
  B[lower.tri(B)] <- rep_len(c(0.10, -0.07, 0.04), choose(r, 2))
  eta <- tcrossprod(matrix(rnorm(n * r), n), B)
  eta[, 1L] <- eta[, 1L] + sin(6 * d$x)
  totals <- N + sample(1:150, n)
  d$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, totals[i], exp(c(0, eta[i, ]))))
  }, integer(r + 1L)))
  colnames(d$y) <- letters[seq_len(r + 1L)]
  d
}
