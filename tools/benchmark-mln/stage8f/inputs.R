# Small matched evaluations at the generating log odds and loadings.
source("tools/benchmark-mln/stage8d/community.R")
inputs <- function(J, r, mixed, threads) {
  ns <- asNamespace("inlaws")
  sim <- high_community(r, J, sigma = 0.32)
  B <- sim$B[-1L, ]
  anchors <- ns$.mln_factor_anchors(B)
  B <- ns$.mln_factor_triangular(B, anchors)
  n <- rowSums(sim$data$y)
  rows <- c(which.min(n), which.max(n))
  y <- sim$data$y[rows, , drop = FALSE]
  f <- multinomial_logistic_normal(J - 1L, rank = r, anchors = anchors + 1L,
                 sigma = if (!mixed) 0, sparse_level = 5L)
  f$nthreads <- threads
  eta <- cbind(sim$mu[rows, ], if (mixed) rep(log(sim$sigma), length(rows)),
      matrix(B[f$loading.map], nrow(y), nrow(f$loading.map), byrow = TRUE))
  stopifnot(ncol(eta) == f$nlp)
  list(y = y, eta = eta, family = f)
}
