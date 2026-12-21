# Time just the REML gradient likelihood callback at the same EFS solution.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage5/system.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 3:4)
stage <- as.integer(args[1L])
options(inlaws.mln.stage = stage)
g <- readRDS(args[2L])
f <- g$family
f$ll <- getFromNamespace(".mln_ll", "inlaws")
profile <- length(args) == 4L
if (profile) {
  source("tools/benchmark-mln/stage5/profile.R")
  f <- profile_family(f)
}
X <- predict(g, type = "lpmatrix")
beta <- coef(g)
wt <- g$prior.weights
y <- g$y
n <- nrow(y)
stopifnot(stage %in% 7:8, f$family == "multinomial_logistic_normal",
          g$optimizer[1L] == "efs", g$outer.info$conv == "full convergence",
          length(wt) == n, all(wt == 1), !length(unlist(g$offset)))
sys <- penalized_system(g, f$ll(y, X, beta, wt, f, deriv = 1L)$lbb)
rm(g)
invisible(gc(reset = TRUE))
if (profile) {
  start_profile(paste0(args[4L], ".prof"))
  utils::Rprofmem(paste0(args[4L], ".mem"))
}
start <- proc.time()
ll <- f$ll(y, X, beta, wt, f, deriv = 2L, fh = sys$V, d1b = sys$db, ncv = FALSE)
time <- proc.time() - start
if (profile) {
  utils::Rprofmem(NULL)
  stop_profile()
}
stopifnot(length(ll$d1H) == ncol(sys$db), is.numeric(ll$d1H))
stats <- data.frame(J = ncol(y), n, rank = f$rank, directions = ncol(sys$db),
                    block = f$ncv.block, stage, cpu = sum(time[1:2]),
                    elapsed = time[["elapsed"]], V_diff = sys$check)
value <- ll[c("l", "l0", "lb", "lbb", "d1H")]
saveRDS(list(stats = stats, value = value), args[3L], compress = FALSE)
