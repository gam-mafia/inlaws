# Probe row products in two whole neighbourhoods. This is a feasibility
# check for a future batched kernel, not an NCV fit or a full gradient.
# Rscript --vanilla tools/benchmark-mln/stage6c/neighbourhoods.R STAGE5_DIR OUTPUT_DIR
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage5/system.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
options(inlaws.mln.stage = 8L)
derive <- getFromNamespace(".mln_deriv", "inlaws")
predictors <- getFromNamespace(".dirichlet_eta", "inlaws")
qcv <- getFromNamespace("C_mln_qcv", "inlaws")

probe <- function(key) {
  g <- readRDS(file.path(args[1L], paste0(key, "-efs-timed.rds")))
  f <- g$family
  f$ll <- getFromNamespace(".mln_ll", "inlaws")
  f$ncv <- getFromNamespace(".mln_ncv", "inlaws")
  f$qapprox <- TRUE
  X <- predict(g, type = "lpmatrix")
  wt <- g$prior.weights
  b <- coef(g)
  y <- g$y
  n <- nrow(y)
  stopifnot(!length(unlist(g$offset)), all(wt == 1), f$rank == 2L)
  ll <- f$ll(y, X, b, wt, f, deriv = 1L, ncv = TRUE)
  sys <- penalized_system(g, ll$lbb)
  rows <- c(1:3, (n - 2L):n)
  ends <- c(3L, 6L)
  nei <- list(a = rows, ma = ends, d = rows, md = ends, jackknife = FALSE)
  cv <- f$ncv(X, y, wt, nei, b, f, ll, H = sys$H, Hi = sys$V, deriv = 0L)
  eta <- predictors(X, b, NULL)[rows, , drop = FALSE]
  u <- eta - attr(cv$NCV, "eta.cv")
  directions <- lapply(seq_len(ncol(sys$db)), function(s)
    predictors(X, sys$db[, s], NULL)[rows, , drop = FALSE])
  y <- y[rows, , drop = FALSE]
  products <- function(fun) c(list(fun(u)), lapply(directions, fun))

  # Reuse one packed tensor. Recover all mixed products by polarization
  # for an independent reference. The production deletion code has its
  # own simultaneous algorithm for the smoothing directions.
  invisible(gc())
  t0 <- proc.time()
  third <- derive(y, eta, NULL, f, order = 3L)$l3
  t1 <- proc.time()
  square <- function(a) .Call(qcv, third, a, seq_len(nrow(y)))
  packed <- c(list(square(u)), lapply(directions, function(v)
    (square(u + v) - square(u - v)) / 4))
  t2 <- proc.time()
  rm(third)
  pair <- which(upper.tri(f$tri$i2, diag = TRUE), arr.ind = TRUE)
  pair <- pair[order(pair[, 1L], pair[, 2L]), , drop = FALSE]
  a <- pair[, 1L]
  b <- pair[, 2L]
  ua <- u[, a, drop = FALSE]
  ub <- u[, b, drop = FALSE]
  direct <- function(v) {
    A <- (ua * v[, b, drop = FALSE] + ub * v[, a, drop = FALSE]) / 2
    derive(y, eta, NULL, f, order = 3L, metric = A)$contracted
  }
  invisible(gc())
  t3 <- proc.time()
  repeated <- products(direct)
  t4 <- proc.time()
  errors <- mapply(function(x, y) max(abs(x - y)), packed, repeated)
  stopifnot(all(is.finite(errors)), max(errors) < 1e-8)
  data.frame(case = key, rows = length(rows), directions = length(directions),
             packed_build_cpu = sum((t1 - t0)[1:2]), packed_products_cpu = sum((t2 - t1)[1:2]),
             repeated_direct_cpu = sum((t4 - t3)[1:2]),
             max_abs_square = errors[1L], max_abs_mixed = max(errors[-1L]))
}
results <- do.call(rbind, lapply(c("30-105-mln2", "70-180-mln2"), probe))
dir.create(args[2L], showWarnings = FALSE, recursive = TRUE)
write.csv(results, file.path(args[2L], "neighbourhoods.csv"), row.names = FALSE)
print(results)
