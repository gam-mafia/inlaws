# Reuse the stage 5 trends and add a third independent residual factor.
source("tools/benchmark-mln/stage5/community.R")
rank_three_data <- function(J = 30L, n = 105L) {
  sim <- community(J, n)
  angle <- atan2(sim$B[-1L, 2L] / 0.39, sim$B[-1L, 1L] / 0.55)
  B <- cbind(sim$B, c(0, 0.42 * cos(2 * angle)))
  set.seed(8000L + J)
  U <- matrix(rnorm(n * 3L), n, 3L)
  mu <- cbind(0, sim$mu)
  eta <- mu + tcrossprod(U, B) + matrix(rnorm(n * J, sd = sim$sigma), n)
  totals <- rowSums(sim$train$y)
  d <- sim$train
  d$y[] <- t(vapply(seq_len(n), function(i)
    drop(rmultinom(1L, totals[i], exp(eta[i, ]))), integer(J)))
  stopifnot(all(colSums(d$y) > 0), identical(rowSums(d$y), totals))
  list(data = d, B = B, U = U, sigma = sim$sigma)
}
