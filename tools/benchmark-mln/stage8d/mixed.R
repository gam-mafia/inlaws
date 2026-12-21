# Test the joint score, including a common log SD, on sparse community data.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8d/community.R")
out <- commandArgs(trailingOnly = TRUE)[1L]
eval_mass <- getFromNamespace(".mln_deriv", "inlaws")
rotate <- getFromNamespace(".mln_factor_triangular", "inlaws")
pivot <- getFromNamespace(".mln_factor_anchors", "inlaws")
study <- function(J, r) {
  sim <- high_community(r, J, sigma = 0.32)
  B <- sim$B[-1L, ]
  anchors <- pivot(B)
  B <- rotate(B, anchors)
  stopifnot(max(abs(tcrossprod(B) - tcrossprod(sim$B[-1L, ]))) < 1e-10)
  totals <- rowSums(sim$data$y)
  rows <- c(which.min(totals), which.max(totals))
  y <- sim$data$y[rows, , drop = FALSE]
  run <- function(value) {
    sparse <- value <= 6L
    f <- multinomial_logistic_normal(J - 1L, rank = r, anchors = anchors + 1L,
        sparse_level = if (sparse) value, factor_nodes = if (!sparse) value)
    f$nthreads <- 2L
    eta <- cbind(sim$mu[rows, ], log(sim$sigma),
        matrix(B[f$loading.map], nrow(y), nrow(f$loading.map), byrow = TRUE))
    elapsed <- system.time(z <- eval_mass(y, eta, NULL, f, 1L))[["elapsed"]]
    message(J, " categories, rank ", r, ", rule ", value, ", ", elapsed, " seconds")
    stopifnot(all(is.finite(z$l1)), all(is.finite(z$l0)))
    list(values = z, seconds = elapsed)
  }
  ref <- run(9L)$values
  do.call(rbind, lapply(4:7, function(value) {
    z <- run(value)
    data.frame(J, rank = r, rule = if (value <= 6) paste0("L", value) else "product7",
       seconds = z$seconds, min_total = min(totals), max_total = max(totals),
       zeros = mean(y == 0), max_mass = max(abs(z$values$l0 - ref$l0)),
       max_score = max(abs(z$values$l1 - ref$l1)))
  }))
}
results <- list()
for (r in 4:5) for (J in c(30L, 70L)) {
  results[[length(results) + 1L]] <- study(J, r)
  write.csv(do.call(rbind, results), file.path(out, "mixed.csv"), row.names = FALSE)
}
