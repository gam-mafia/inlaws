# Each training sample and test sample has its own independent draw of
# residual factors and logit noise. Replicates share only x and the truth.
community <- function(J, n, seed = 5067L) {
  set.seed(seed + J * 1000L + n)
  K <- J - 1L
  x <- seq(0, 1, length.out = n)
  taxa <- sprintf("t%02d", seq_len(J))
  # A moderately abundant reference. The other categories include rare
  # and dominant taxa with a range of curvatures, slopes and amplitudes.
  baseline <- sample(seq(-2, 1.65, length.out = K))
  phase <- runif(K, -pi, pi)
  mu <- outer(x - 0.5, runif(K, -1.1, 1.1)) +
    sweep(sin(outer(2 * pi * x, phase, "+")), 2, runif(K, 0.35, 1), "*")
  mu <- sweep(mu, 2, baseline, "+")
  colnames(mu) <- taxa[-1L]
  angle <- sample(2 * pi * seq_len(K) / K)
  B <- rbind(0, cbind(0.55 * cos(angle), 0.39 * sin(angle)))
  rownames(B) <- taxa
  sigma <- 0.32
  draw <- function() {
    d <- data.frame(x = x)
    eta <- cbind(0, mu) + tcrossprod(matrix(rnorm(n * 2L), n), B) +
      matrix(rnorm(n * J, sd = sigma), n)
    totals <- sample(85:200, n, replace = TRUE)
    d$y <- t(vapply(seq_len(n), function(i) {
      drop(rmultinom(1L, totals[i], exp(eta[i, ])))
    }, integer(J)))
    colnames(d$y) <- taxa
    d
  }
  train <- draw()
  test <- draw()
  stopifnot(all(colSums(train$y) > 0), all(rowSums(train$y) > 0))
  list(train = train, test = test, mu = mu, B = B, sigma = sigma)
}

# Average over fresh residuals independently of the family's quadrature.
# Use common random numbers across x, antithetic pairs and batches.
reference_prob <- function(sim, pairs = 32768L, batch = 1024L) {
  set.seed(917)
  J <- nrow(sim$B)
  stopifnot(pairs %% batch == 0L)
  rates <- exp(cbind(0, sim$mu))
  prob <- matrix(0, nrow(rates), J)
  for (i in seq_len(pairs %/% batch)) {
    e <- tcrossprod(matrix(rnorm(2L * batch), batch), sim$B) +
      matrix(rnorm(batch * J, sd = sim$sigma), batch)
    r <- exp(rbind(e, -e))
    prob <- prob + (1 / tcrossprod(rates, r)) %*% r
  }
  prob <- rates * prob / (2 * pairs)
  stopifnot(max(abs(rowSums(prob) - 1)) < 1e-10)
  colnames(prob) <- rownames(sim$B)
  prob
}
