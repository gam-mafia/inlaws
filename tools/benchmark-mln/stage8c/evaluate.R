# Evaluate a single gradient at the same coefficients, smoothing parameters
# and global penalized system. Compare integration, holding the solve fixed.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage5/system.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 5L)
source("inst/tinytest/helpers-ncv-neighbourhoods.R")
threads <- as.integer(args[1L])
backend <- getFromNamespace(".mln_parallel", "inlaws")()
stopifnot(threads > 0L, threads == 1L || backend != "serial")
g <- readRDS(args[2L])$fit
method <- match.arg(args[3L], c("reml", "ncv", "qncv"))
f <- g$family
f$ll <- getFromNamespace(".mln_ll", "inlaws")
f$ncv <- getFromNamespace(".mln_ncv", "inlaws")
X <- predict(g, type = "lpmatrix")
beta <- coef(g)
wt <- g$prior.weights
y <- g$y
n <- nrow(y)
stopifnot(f$family == "multinomial_logistic_normal", g$optimizer[1L] == "efs",
          g$outer.info$conv == "full convergence", length(wt) == n,
          all(wt == 1), !length(unlist(g$offset)), n %% 3L == 0L)
# Build the baseline Hessian once per process using the product fit.
f$nthreads <- threads
sys <- penalized_system(g, f$ll(y, X, beta, wt, f, deriv = 1L)$lbb)
rule <- match.arg(args[5L], c("product", "nested4", "nested5"))
level <- switch(rule, product = NULL, nested4 = 4L, nested5 = 5L)
anchors <- match(f$anchor.categories, f$category.names)
candidate <- multinomial_logistic_normal(f$K, rank = 3L, sparse_level = level,
                                          anchors = anchors, refcat = f$refcat)
stopifnot(identical(f$loading.map, candidate$loading.map), n == 105L, f$K == 29L)
f <- candidate
rm(g, candidate)
nei <- grouped_neighbours(n)
folds <- if (method == "reml") 0L else length(nei$d) %/% 3L
f$nthreads <- f$ncv.threads <- threads
f$qapprox <- method == "qncv"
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
stats <- data.frame(rule, reused = if (folds) cv$mln.reused else 0L, J = ncol(y), n, rank = f$rank, method, folds,
                    directions = ncol(sys$db), block = f$ncv.block, backend, threads,
                    ll_elapsed = (mid - start)[["elapsed"]],
                    cv_elapsed = (end - mid)[["elapsed"]],
                    elapsed = (end - start)[["elapsed"]], cpu = sum((end - start)[1:2]),
                    V_diff = sys$check)
saveRDS(list(stats = stats, value = value), args[4L], compress = FALSE)
