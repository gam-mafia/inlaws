# Check a directional REML contraction without forming the cubic tensor.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8d/community.R")
out <- commandArgs(trailingOnly = TRUE)[1L]
eval_mass <- getFromNamespace(".mln_deriv", "inlaws")
rotate <- getFromNamespace(".mln_factor_triangular", "inlaws")
pivot <- getFromNamespace(".mln_factor_anchors", "inlaws")
study <- function(J, r, level = 5L) {
  truth <- high_community(r, J, sigma = 0.32)
  B <- truth$B[-1L, ]
  anchors <- pivot(B)
  B <- rotate(B, anchors)
  f <- multinomial_logistic_normal(J - 1L, rank = r, anchors = anchors + 1L,
                                    sparse_level = level)
  f$nthreads <- 2L
  p <- f$nlp
  v <- cos(seq_len(p))
  v <- v / sqrt(sum(v^2))
  metric <- matrix(0, 1L, choose(p + 1, 2L))
  metric[1L, f$tri$i2] <- outer(v, v)
  i <- which.max(rowSums(truth$data$y))
  y <- truth$data$y[i, , drop = FALSE]
  eta <- rbind(c(truth$mu[i, ], log(truth$sigma), B[f$loading.map]))
  elapsed <- system.time({
    z <- eval_mass(y, eta, NULL, f, 3L, metric = metric)
  })[["elapsed"]]
  h <- 0.001
  shift <- function(h) eval_mass(y, eta + h * v, NULL, f, 1L)$l1
  plus <- shift(h)
  minus <- shift(-h)
  Hd <- matrix(z$l2[1L, f$tri$i2], p) %*% v
  expected <- (plus + minus - 2 * z$l1) / h^2
  err <- max(abs(z$contracted - expected))
  message("J = ", J, ", rank = ", r, ", max third error = ", err)
  data.frame(J, rank = r, level, p, seconds = elapsed,
    packed_MiB = 8 * choose(p + 2, 3) / 2^20,
    max_hessian_error = max(abs(drop(Hd) - (plus - minus) / (2 * h))),
    max_third_error = err, max_abs_third = max(abs(z$contracted)))
}
results <- list()
for (r in 4:5) for (J in c(30L, 70L)) {
  results[[length(results) + 1L]] <- study(J, r)
  write.csv(do.call(rbind, results), file.path(out, "trace.csv"), row.names = FALSE)
}
