# Add two further directions to the stage 8a count simulation. Independent
# logit noise can be included for fixed-parameter comparisons.
source("tools/benchmark-mln/stage5/community.R")
high_community <- function(rank, J = 30L, n = 105L, sigma = 0) {
  sim <- community(J, n)
  angle <- atan2(sim$B[-1L, 2L] / 0.39, sim$B[-1L, 1L] / 0.55)
  B <- cbind(sim$B, c(0, 0.42 * cos(2 * angle)), c(0, 0.36 * sin(2 * angle)),
             c(0, 0.32 * cos(3 * angle)))[, seq_len(rank)]
  set.seed(8000L + J)
  draw <- function(d) {
    U <- matrix(rnorm(n * rank), n, rank)
    eta <- cbind(0, sim$mu) + tcrossprod(U, B)
    if (sigma > 0) eta <- eta + matrix(rnorm(n * J, sd = sigma), n)
    totals <- rowSums(d$y)
    d$y[] <- t(vapply(seq_len(n), function(i)
      drop(rmultinom(1L, totals[i], exp(eta[i, ]))), integer(J)))
    stopifnot(all(colSums(d$y) > 0), identical(rowSums(d$y), totals))
    list(data = d, U = U)
  }
  train <- draw(sim$train)
  test <- draw(sim$test)
  list(data = train$data, test = test$data, B = B, U = train$U, mu = sim$mu, sigma = sigma)
}
