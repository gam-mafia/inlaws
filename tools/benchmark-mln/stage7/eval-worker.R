# Internal worker. Restore the EFS solution with the current callbacks.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage5/system.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
options(inlaws.mln.stage = 8L)
threads <- as.integer(args[1L])
backend <- getFromNamespace(".mln_parallel", "inlaws")()
stopifnot(threads > 0L, threads == 1L || backend != "serial")
g <- readRDS(args[2L])
method <- match.arg(args[3L], c("reml", "ncv", "qncv"))
f <- g$family
f$ll <- getFromNamespace(".mln_ll", "inlaws")
f$ncv <- getFromNamespace(".mln_ncv", "inlaws")
f$qapprox <- method == "qncv"
X <- predict(g, type = "lpmatrix")
beta <- coef(g)
wt <- g$prior.weights
y <- g$y
n <- nrow(y)
stopifnot(f$family == "multinomial_logistic_normal", g$optimizer[1L] == "efs",
          g$outer.info$conv == "full convergence", length(wt) == n,
          all(wt == 1), !length(unlist(g$offset)), n %% 3L == 0L)
# Reconstruct the same global penalized system in every worker, including
# the restricted 70-category neighbourhood probes. Exclude setup from timing.
f$nthreads <- 1L
sys <- penalized_system(g, f$ll(y, X, beta, wt, f, deriv = 1L)$lbb)
rm(g)
folds <- 0L
if (method != "reml") {
  rows <- if (ncol(y) == 70L) c(1:3, (n - 2L):n) else seq_len(n)
  ends <- seq.int(3L, length(rows), 3L)
  folds <- length(ends)
  nei <- list(a = rows, ma = ends, d = rows, md = ends, jackknife = FALSE)
}
f$nthreads <- f$ncv.threads <- threads
invisible(gc(reset = TRUE))

if (method == "reml") {
  start <- proc.time()
  ll <- f$ll(y, X, beta, wt, f, deriv = 2L, fh = sys$V, d1b = sys$db, ncv = FALSE)
  end <- mid <- proc.time()
  stopifnot(length(ll$d1H) == ncol(sys$db), is.numeric(ll$d1H))
  value <- ll[c("l", "l0", "lb", "lbb", "d1H")]
} else {
  start <- proc.time()
  ll <- f$ll(y, X, beta, wt, f, deriv = 3L, ncv = TRUE, d1b = sys$db)
  dH <- subtract_penalties(ll$d1H, sys$penalties)
  mid <- proc.time()
  cv <- f$ncv(X, y, wt, nei, beta, f, ll, H = sys$H, Hi = sys$V,
              dH = dH, db = sys$db, deriv = 1L, nt = threads)
  end <- proc.time()
  stopifnot(cv$error == 0L, length(dH) == ncol(sys$db))
  value <- list(score = as.numeric(cv$NCV), gradient = cv$NCV1, Vg = cv$Vg,
                eta = attr(cv$NCV, "eta.cv"), deta = attr(cv$NCV, "deta.cv"),
                l = ll$l, l0 = ll$l0, lb = ll$lb, lbb = ll$lbb, dH = dH)
}
stats <- data.frame(J = ncol(y), n, rank = f$rank, method, folds,
                    directions = ncol(sys$db), block = f$ncv.block, backend, threads,
                    ll_elapsed = (mid - start)[["elapsed"]],
                    cv_elapsed = (end - mid)[["elapsed"]],
                    elapsed = (end - start)[["elapsed"]], cpu = sum((end - start)[1:2]),
                    V_diff = sys$check)
saveRDS(list(stats = stats, value = value), args[4L], compress = FALSE)
