# Assess one complete QNCV gradient after fitting. This separates
# blocking overhead from the outer iteration count and cold start.
suppressPackageStartupMessages(library("inlaws"))
# Reproduce the original stage 5 path, including mgcv's deletion gradients.
options(inlaws.mln.stage = as.integer(Sys.getenv("MLN_STAGE", "4")))
source("tools/benchmark-mln/stage5/system.R")
source("tools/benchmark-mln/stage5/profile.R")
out <- commandArgs(trailingOnly = TRUE)[1L]
g <- readRDS(file.path(out, "30-105-mln2-efs-timed.rds"))
y <- g$y
n <- nrow(y)
wt <- rep(1, n)
beta <- coef(g)
X <- predict(g, type = "lpmatrix")
ends <- seq.int(3L, n, by = 3L)
nei <- list(a = seq_len(n), ma = ends, d = seq_len(n), md = ends, jackknife = FALSE)
f <- g$family
# Replays may use saved models from an earlier build. Keep their parameter
# maps, but measure the callbacks of the currently installed package.
f$ll <- getFromNamespace(".mln_ll", "inlaws")
f$ncv <- getFromNamespace(".mln_ncv", "inlaws")
f$qapprox <- TRUE
sys <- penalized_system(g, f$ll(y, X, beta, wt, f, deriv = 1L)$lbb)

evaluate <- function(block, profile = FALSE) {
  f$ncv.block <- block
  if (profile) {
    f <- profile_family(f)
    start_profile(file.path(out, paste0("replay-", block, ".prof")))
    on.exit(stop_profile())
  }
  a <- proc.time()
  z <- f$ll(y, X, beta, wt, f, deriv = 3L, ncv = TRUE, d1b = sys$db)
  dH <- subtract_penalties(z$d1H, sys$penalties)
  b <- proc.time()
  cv <- f$ncv(X, y, wt, nei, beta, f, z, H = sys$H, Hi = sys$V, dH = dH,
              db = sys$db, deriv = 1L)
  end <- proc.time()
  list(value = c(cv$NCV, cv$NCV1, attr(cv$NCV, "eta.cv"), attr(cv$NCV, "deta.cv")),
       derivatives = sum((b - a)[1:2]), cv = sum((end - b)[1:2]))
}
records <- list()
for (block in c(f$ncv.block, Inf)) {
  invisible(gc())
  a <- evaluate(block)
  if (!length(records)) ref <- a$value
  err <- max(abs(ref - a$value))
  stopifnot(is.finite(err), err < 1e-6)
  invisible(gc())
  p <- evaluate(block, TRUE)
  stopifnot(max(abs(p$value - a$value)) < 1e-7)
  path <- file.path(out, paste0("replay-", block, ".prof"))
  profile <- summarize_profile(path)
  phase <- profile_phases(path)
  records[[length(records) + 1L]] <- data.frame(
    block, dH_cpu = a$derivatives, cv_cpu = a$cv, total_cpu = a$derivatives + a$cv,
    samples = sum(profile$samples), mgcv_deletion_pct = sum(profile$pct[profile$category == "deletion_solver_c"]),
    integration_pct = sum(profile$pct[profile$category == "quadrature_c"]),
    third_pct = phase$pct[phase$category == "mln_third"],
    regenerated_pct = phase$pct[phase$category == "mln_third_ncv"],
    max_abs_difference = err, V_diff = sys$check)
}
results <- do.call(rbind, records)
if (getOption("inlaws.mln.stage") >= 5L)
  names(results)[names(results) == "mgcv_deletion_pct"] <- "inlaws_deletion_pct"
print(results)
write.csv(results, file.path(out, "replay.csv"), row.names = FALSE)
