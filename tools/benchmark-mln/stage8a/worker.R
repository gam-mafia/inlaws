# Measure one packed derivative row, or the full likelihood and Hessian,
# at the known three-factor parameters. No optimisation at 70 categories.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8a/community.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
mode <- match.arg(args[1L], c("whole", "sliced", "hessian"))
count <- as.integer(args[2L])
f <- multinomial_logistic_normal(69L, rank = 3L, factor_nodes = count)
f$nthreads <- as.integer(args[3L])
sim <- rank_three_data(70L, 180L)
n <- if (mode == "hessian") 180L else 1L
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
order <- if (n == 1L) 3L else 2L
timing <- system.time({
  limit <- switch(mode, whole = Inf, sliced = 2^22, hessian = NULL)
  ans <- evaluate(y, eta, rep(1, n), f, order, max_entries = limit)
})
stopifnot(all(vapply(ans, function(x) all(is.finite(x)), logical(1L))))
stats <- data.frame(mode, J = ncol(y), n, rank = f$rank, p = f$nlp, order,
                    nodes = count, threads = f$nthreads,
                    elapsed = timing[["elapsed"]], cpu = sum(timing[1:2]))
print(stats)
saveRDS(list(stats = stats, value = ans), file = args[4L], compress = FALSE)
