# One observation at 70 categories. Compare the default slicing policy
# against an unsliced level 5 rule for all packed third derivatives.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8a/community.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
mode <- match.arg(args[1L], c("product", "nested4", "nested5", "whole5"))
level <- switch(mode, product = NULL, nested4 = 4L, 5L)
f <- multinomial_logistic_normal(69L, rank = 3L, sparse_level = level)
f$nthreads <- 2L
sim <- rank_three_data(70L, 180L)
n <- 1L
B <- sim$B[-1L, ]
pivot <- getFromNamespace(".mln_factor_anchors", "inlaws")(B)
B <- getFromNamespace(".mln_factor_triangular", "inlaws")(B, pivot)
f$loading.map <- getFromNamespace(".mln_loading_map", "inlaws")(f$K, f$rank, pivot)
mu <- community(70L, 180L)$mu[seq_len(n), , drop = FALSE]
eta <- cbind(mu, log(sim$sigma), matrix(B[f$loading.map], n, byrow = TRUE,
                                       ncol = nrow(f$loading.map)))
y <- sim$data$y[seq_len(n), , drop = FALSE]
stopifnot(ncol(eta) == f$nlp, all(rowSums(y) > 0))
evaluate <- getFromNamespace(".mln_factor_deriv", "inlaws")
order <- 3L
timing <- system.time({
  limit <- if (mode == "whole5") Inf
  ans <- evaluate(y, eta, rep(1, n), f, order, max_entries = limit)
})
stopifnot(all(vapply(ans, function(x) all(is.finite(x)), logical(1L))))
stats <- data.frame(mode, J = ncol(y), n, rank = f$rank, p = f$nlp, order,
                    points = getFromNamespace(".mln_factor_count", "inlaws")(f), threads = f$nthreads,
                    elapsed = timing[["elapsed"]], cpu = sum(timing[1:2]))
print(stats)
saveRDS(list(stats = stats, value = ans), file = args[2L], compress = FALSE)
