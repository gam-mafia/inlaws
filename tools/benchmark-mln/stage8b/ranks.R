# Fixed loading directions only. This does not call the compiled rank-three
# derivative kernels for larger ranks or construct a higher-rank gam family.
source("tools/benchmark-mln/stage8b/setup.R")
source("tools/benchmark-mln/stage5/community.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)

# Integrate the conditional multinomial score by row. Working with fixed
# loadings lets us check sensitivity to an orthogonal change of axes.
rank_integral <- function(y, mu, B, rule) {
  n <- nrow(y)
  K <- ncol(mu)
  r <- ncol(B)
  stopifnot(nrow(B) == K, ncol(rule$nodes) == r, ncol(y) == K + 1L)
  base <- multinomial_logistic_normal(K, sigma = 0)
  grid <- getFromNamespace(".mln_product_grid", "inlaws")
  points <- getFromNamespace(".mln_product_points", "inlaws")
  derivative <- getFromNamespace(".mln_deriv", "inlaws")
  L <- lapply(seq_len(r), function(k) matrix(B[, k], n, K, byrow = TRUE))
  transform <- grid(y, mu, L, base, list(x = 0, logw = 0))
  transform$nodes <- rule$nodes
  transform$weights <- log(abs(rule$weights)) + rowSums(rule$nodes^2) / 2
  m <- nrow(rule$nodes)
  score <- matrix(NA_real_, n, K * (r + 1L))
  logmass <- cancellation <- numeric(n)
  for (i in seq_len(n)) {
    pt <- points(transform, i)
    eta <- sweep(tcrossprod(pt$u, B), 2L, mu[i, ], "+")
    cond <- derivative(y[rep(i, m), , drop = FALSE], eta, NULL, base, as.integer(m > 1L))
    post <- mln_signed_normalise(cond$l0 + pt$logw, 1L, sign(rule$weights))
    w <- drop(post$prob)
    logmass[i] <- post$logmass
    cancellation[i] <- sum(abs(w))
    # Conditional score for loading B[j,k] is score for mu[j] times u[k].
    if (m > 1L)
      score[i, ] <- c(crossprod(w, cond$l1), crossprod(cond$l1, w * pt$u))
  }
  list(logmass = logmass, score = score, cancellation = cancellation)
}

sim <- community(30L, 105L)
rows <- round(seq(1, nrow(sim$mu), length.out = 12L))
mu <- sim$mu[rows, ]
angle <- atan2(sim$B[-1L, 2L] / 0.39, sim$B[-1L, 1L] / 0.55)
B <- cbind(sim$B[-1L, ], 0.42 * cos(2 * angle), 0.36 * sin(2 * angle),
           0.32 * cos(3 * angle))
set.seed(8105)
eta <- mu + tcrossprod(matrix(rnorm(nrow(mu) * ncol(B)), nrow(mu)), B)
totals <- rowSums(sim$train$y)[rows]
y <- t(vapply(seq_len(nrow(mu)), function(i)
  drop(rmultinom(1L, totals[i], exp(c(0, eta[i, ])))), integer(30L)))

compare_rank <- function(r) {
  A <- B[, seq_len(r)]
  rotated <- A %*% qr.Q(qr(matrix(rnorm(r^2), r)))
  stopifnot(max(abs(tcrossprod(A) - tcrossprod(rotated))) < 1e-12)
  rules <- list(
    product11 = mln_product_rule(r, 11L),
    product9 = mln_product_rule(r, 9L),
    product7 = mln_product_rule(r, 7L),
    laplace = mln_product_rule(r, 1L),
    sparse3 = mln_sparse_rule(r, 3L),
    sparse4 = mln_sparse_rule(r, 4L),
    sparse5 = mln_sparse_rule(r, 5L),
    nested3 = mln_sparse_rule(r, 3L, nested = TRUE),
    nested4 = mln_sparse_rule(r, 4L, nested = TRUE),
    nested5 = mln_sparse_rule(r, 5L, nested = TRUE),
    nested6 = mln_sparse_rule(r, 6L, nested = TRUE),
    reflect2048 = mln_qmc_rule(r, 2048L, 8L, reflect = TRUE),
    reflect8192 = mln_qmc_rule(r, 8192L, 8L, reflect = TRUE),
    qmc512 = mln_qmc_rule(r, 512L, 8L),
    qmc2048 = mln_qmc_rule(r, 2048L, 8L),
    qmc8192 = mln_qmc_rule(r, 8192L, 8L)
  )
  ref <- NULL
  compare <- function(key) {
    message("Rank ", r, " ", key)
    rule <- rules[[key]]
    time <- system.time(val <- rank_integral(y, mu, A, rule))[["elapsed"]]
    if (key == "product11") ref <<- val
    other <- rank_integral(y, mu, rotated, rule)
    stopifnot(all(is.finite(val$logmass)), all(is.finite(other$logmass)),
              key == "laplace" || all(is.finite(val$score)))
    data.frame(rank = r, rule = key, points = nrow(rule$nodes),
      degree = if (is.null(rule$degree)) NA_integer_ else rule$degree,
      seconds = time, max_cancellation = max(val$cancellation),
      max_logmass = max(abs(val$logmass - ref$logmass)),
      max_score = max(abs(val$score - ref$score)),
      max_rotation = max(abs(val$logmass - other$logmass)))
  }
  do.call(rbind, lapply(names(rules), compare))
}
study <- do.call(rbind, lapply(3:5, compare_rank))
print(study)
write.csv(study, file.path(args[1L], "ranks.csv"), row.names = FALSE)
