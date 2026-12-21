# Isolate the cost of an extra smoothing direction in a real fitted
# problem. Use the same fitted beta, X, H and observations throughout.
suppressPackageStartupMessages(library("inlaws"))
# Reproduce the original stage 5 path, including mgcv's deletion gradients.
options(inlaws.mln.stage = 4L)
out <- commandArgs(trailingOnly = TRUE)[1L]
source("tools/benchmark-mln/stage5/system.R")
probe <- function(path) {
  g <- readRDS(path)
  f <- g$family
  K <- f$K
  X <- predict(g, type = "lpmatrix")
  y <- g$y
  n <- nrow(y)
  beta <- coef(g)
  wt <- rep(1, n)
  # Retain this modest-size rank-zero third array for the probe, so
  # recomputing it cannot contaminate the timing of the deletion kernel.
  f$ncv.block <- Inf
  f$qapprox <- TRUE
  z <- getFromNamespace(".mln_deriv", "inlaws")(y, fitted(g), wt, f, 3L)
  gh <- getFromNamespace(".mln_gh", "inlaws")
  sys <- penalized_system(g, gh(X, z, f)$lbb)
  # Two non-overlapping neighbourhoods of three whole compositions.
  i <- c(1:3, (n - 2L):n)
  ends <- c(3L, 6L)
  nei <- list(a = i, ma = ends, d = i, md = ends, jackknife = FALSE)
  # Give R a warm-up call before timing short intervals. Alternate the
  # order of the direction counts and retain every replicate.
  measure <- function(m, replicate) {
    dir <- sys$db[, seq_len(m), drop = FALSE]
    t1 <- system.time(part <- gh(X, z, f, dir, 2L))
    dH <- subtract_penalties(part$d1H, sys$penalties)
    t2 <- system.time(cv <- f$ncv(X, y, wt, nei, beta, f, z, H = sys$H, Hi = sys$V,
                                   dH = dH, db = dir, deriv = 1L))
    value <- c(cv$NCV, cv$NCV1[1L], attr(cv$NCV, "eta.cv"))
    if (replicate == 0L) return(value)
    diff <- max(abs(value - ref))
    stopifnot(is.finite(diff), diff < 1e-7)
    data.frame(
      J = K + 1L, n, replicate, directions = m, folds = length(ends),
      dH_cpu = sum(t1[1:2]), cv_cpu = sum(t2[1:2]),
      dH_elapsed = t1[["elapsed"]], cv_elapsed = t2[["elapsed"]],
      max_diff = diff, V_diff = sys$check)
  }
  ref <- measure(1L, 0L)
  result <- list()
  for (i in seq_len(5L)) {
    sizes <- c(1L, 5L, K)
    if (i %% 2L == 0L) sizes <- rev(sizes)
    for (m in sizes) result[[length(result) + 1L]] <- measure(m, i)
  }
  do.call(rbind, result)
}
paths <- file.path(out, paste0(c("30-105", "70-180"), "-mln0-efs-timed.rds"))
results <- do.call(rbind, lapply(paths, probe))
print(aggregate(cbind(dH_cpu, cv_cpu) ~ J + directions, results, median))
write.csv(results, file.path(out, "directions.csv"), row.names = FALSE)
