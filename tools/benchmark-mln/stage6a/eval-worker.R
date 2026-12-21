# Internal fresh-process worker for evaluate.R. Use the EFS solution to
# separate the cost of a single score and gradient from outer iteration count.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage5/system.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 5:7)
profile_allocations <- length(args) >= 6L
stage <- as.integer(args[1L])
options(inlaws.mln.stage = stage)
g <- readRDS(args[2L])
method <- match.arg(args[3L], c("ncv", "qncv"))
subset <- as.logical(args[4L])
f <- g$family
# Read the fitted loading map and parameters but use the installed callbacks.
f$ll <- getFromNamespace(".mln_ll", "inlaws")
f$ncv <- getFromNamespace(".mln_ncv", "inlaws")
f$qapprox <- method == "qncv"
if (stage >= 7L && nzchar(Sys.getenv("MLN_CACHE_MIB"))) {
  f$ncv.cache <- as.numeric(Sys.getenv("MLN_CACHE_MIB"))
  stopifnot(is.finite(f$ncv.cache), f$ncv.cache >= 0)
}
X <- predict(g, type = "lpmatrix")
beta <- coef(g)
wt <- g$prior.weights
y <- g$y
n <- nrow(y)
stopifnot(stage %in% 4:7, f$family == "multinomial_logistic_normal",
          g$optimizer[1L] == "efs", g$outer.info$conv == "full convergence",
          length(wt) == n, all(wt == 1), !length(unlist(g$offset)), n %% 3L == 0L)
rows <- if (subset) c(1:3, (n - 2L):n) else seq_len(n)
ends <- seq.int(3L, length(rows), 3L)
nei <- list(a = rows, ma = ends, d = rows, md = ends, jackknife = FALSE)
sys <- penalized_system(g, f$ll(y, X, beta, wt, f, deriv = 1L)$lbb)
rm(g)
invisible(gc(reset = TRUE))

start <- proc.time()
if (length(args) == 7L) Rprofmem(args[7L])
ll <- f$ll(y, X, beta, wt, f, deriv = 3L, ncv = TRUE, d1b = sys$db)
dH <- subtract_penalties(ll$d1H, sys$penalties)
if (length(args) == 7L) Rprofmem(NULL)
mid <- proc.time()
if (profile_allocations) Rprofmem(args[6L])
cv <- f$ncv(X, y, wt, nei, beta, f, ll, H = sys$H, Hi = sys$V,
            dH = dH, db = sys$db, deriv = 1L)
if (profile_allocations) Rprofmem(NULL)
end <- proc.time()
stopifnot(cv$error == 0L)
if (stage >= 7L) message("Reused rows: ", if (is.null(cv$mln.reused)) 0 else cv$mln.reused)
stats <- data.frame(J = ncol(y), n, rank = f$rank, method, folds = length(ends),
                    directions = ncol(sys$db), block = f$ncv.block, stage,
                    dH_cpu = sum((mid - start)[1:2]), cv_cpu = sum((end - mid)[1:2]),
                    cpu = sum((end - start)[1:2]), elapsed = (end - start)[["elapsed"]],
                    V_diff = sys$check)
value <- list(score = as.numeric(cv$NCV), gradient = cv$NCV1, Vg = cv$Vg,
              eta = attr(cv$NCV, "eta.cv"), deta = attr(cv$NCV, "deta.cv"),
              l = ll$l, l0 = ll$l0, lb = ll$lb, lbb = ll$lbb, dH = dH)
# Keep comparisons out of the measured process and avoid joining large matrices.
saveRDS(list(stats = stats, value = value), args[5L], compress = FALSE)
