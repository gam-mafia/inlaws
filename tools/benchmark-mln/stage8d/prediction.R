# Compare high-rank response means and count CDFs to independently
# randomized Sobol averages. Run from the package root, e.g.
# Rscript --vanilla tools/benchmark-mln/stage8d/prediction.R results.csv
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8d/community.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)

# One fresh standard normal vector per composition. The reference rotates
# neither the loadings nor the draws. qrng is only needed for this benchmark.
reference <- function(truth, y, seed, n = 32768L) {
  J <- ncol(y)
  k <- ncol(truth$B)
  z <- qnorm(qrng::sobol(n, J + k, randomize = "digital.shift", seed = seed))
  e <- tcrossprod(z[, seq_len(k)], truth$B) + truth$sigma * z[, k + seq_len(J)]
  x <- exp(sweep(rbind(e, -e), 2L, c(0, truth$mu[1L, ]), "+"))
  p <- x / rowSums(x)
  lower <- pbinom(rep(as.numeric(y), each = 2L * n), sum(y), p)
  c(colMeans(p), colMeans(matrix(lower, ncol = J)))
}

validate <- function(J, rank, sigma) {
  truth <- high_community(rank, J = J, sigma = sigma)
  B <- truth$B[-1L, ]
  pivot <- getFromNamespace(".mln_factor_anchors", "inlaws")(B)
  tri <- getFromNamespace(".mln_factor_triangular", "inlaws")(B, pivot)
  f <- multinomial_logistic_normal(J - 1L, rank = rank, anchors = pivot + 1L,
                                  sigma = if (sigma == 0) 0 else NULL)
  beta <- c(truth$mu[1L, ], if (sigma > 0) log(sigma), tri[f$loading.map])
  y <- truth$data$y[1L, , drop = FALSE]
  fit <- f$predict(f, eta = rbind(beta))$fit
  d <- f$gratia_diagnostics(rbind(beta), 1, 1, y)
  lower <- d$cdf(y)
  stopifnot(all(fit >= 0), abs(sum(fit) - 1) < 1e-10,
            max(abs(d$mean / sum(y) - fit)) < 1e-10,
            max(abs(lower + d$cdf(y, lower_tail = FALSE) - 1)) < 1e-10)
  set.seed(720)
  ref <- vapply(1:4, function(i) reference(truth, y, i), numeric(2L * J))
  error <- abs(c(fit, lower) - rowMeans(ref))
  se <- apply(ref, 1L, sd) / sqrt(ncol(ref))
  j <- seq_len(J)
  data.frame(J, rank, sigma, total = sum(y),
             mean_max_abs = max(error[j]), mean_ref_max_se = max(se[j]),
             cdf_max_abs = max(error[-j]), cdf_ref_max_se = max(se[-j]))
}
grid <- expand.grid(rank = 4:5, J = c(30L, 70L), sigma = c(0, 0.32))
result <- do.call(rbind, lapply(seq_len(nrow(grid)), function(i)
  validate(grid$J[i], grid$rank[i], grid$sigma[i])))
print(result)
write.csv(result, args[1L], row.names = FALSE)
