# Freeze the stage 8a benchmark and the rows selected by its sensitivity test.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
g <- readRDS(args[1L])$fit
y <- g$y
eta <- as.matrix(g$linear.predictors)
f <- g$family
stopifnot(f$rank == 3L, f$factor_nodes == 7L, f$nodes == 15L,
          nrow(y) == 105L, ncol(y) == 30L, f$n.sd == 1L,
          g$outer.info$conv == "full convergence")
f$nthreads <- 2L
evaluate <- getFromNamespace(".mln_deriv", "inlaws")
initial <- evaluate(y, eta, NULL, f, 0L)$l0
stopifnot(abs(sum(initial) - g$l) < 1e-7)
fine <- f
fine$factor_nodes <- 11L
mass <- evaluate(y, eta, NULL, fine, 0L)$l0
totals <- rowSums(y)
ix <- unique(c(which.min(totals), which.max(totals), which.max(abs(initial - mass))))
fine$factor_nodes <- 15L
derivatives <- evaluate(y[ix, , drop = FALSE], eta[ix, , drop = FALSE], NULL, fine, 3L)
print(ix)
print(max(abs(derivatives$l0 - mass[ix])))
saveRDS(list(y = y, eta = eta, f = f, ix = ix, mass = mass, derivatives = derivatives),
        args[2L], compress = FALSE)
