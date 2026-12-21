# At each independently optimised fit, hold sp and beta fixed. Reconstruct
# the penalised system in the original coordinates and cross-check all three
# deletion routines there. Compare against the saved criterion as well.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage5/system.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
audit <- function(path) {
  g <- readRDS(path)
  f <- g$family
  f$ll <- getFromNamespace(".mln_ll", "inlaws")
  f$ncv <- getFromNamespace(".mln_ncv", "inlaws")
  f$qapprox <- identical(g$method, "QNCV")
  stopifnot(g$method %in% c("NCV", "QNCV"), g$outer.info$conv == "full convergence",
            isTRUE(all(g$prior.weights == 1)), nrow(g$y) == 105L, length(g$sp) == 29L)
  beta <- coef(g)
  X <- predict(g, type = "lpmatrix")
  y <- g$y
  wt <- g$prior.weights
  ix <- seq_len(nrow(y))
  ends <- seq.int(3L, nrow(y), by = 3L)
  nei <- list(a = ix, ma = ends, d = ix, md = ends, jackknife = FALSE)
  old <- options(inlaws.mln.stage = 4L)
  on.exit(options(old))
  sys <- penalized_system(g, f$ll(y, X, beta, wt, f, deriv = 1L)$lbb)
  z <- f$ll(y, X, beta, wt, f, deriv = 3L, ncv = TRUE, d1b = sys$db)
  dH <- subtract_penalties(z$d1H, sys$penalties)
  eval_at <- function(stage) {
    options(inlaws.mln.stage = stage)
    a <- f$ncv(X, y, wt, nei, beta, f, z, H = sys$H, Hi = sys$V,
               dH = dH, db = sys$db, deriv = 1L)
    list(criterion = as.numeric(a$NCV), gradient = a$NCV1, Vg = a$Vg,
         links = attr(a$NCV, "eta.cv"), derivatives = attr(a$NCV, "deta.cv"))
  }
  ref <- eval_at(4L)
  saved <- abs(ref$criterion - as.numeric(g$NCV))
  do.call(rbind, lapply(5:6, function(stage) {
    err <- mapply(function(a, b) max(abs(a - b)), ref, eval_at(stage))
    stopifnot(all(is.finite(err)), max(err) < 1e-7, saved < 1e-6)
    data.frame(model = paste0("mln", f$rank), method = tolower(g$method), stage,
               saved_diff = saved, inverse_diff = sys$check, as.list(err))
  }))
}
rows <- list()
for (i in 1:2) {
  files <- list.files(args[i], "^30-105-mln[012]-q?ncv-timed[.]rds$", full.names = TRUE)
  for (p in files) {
    message("Checking ", basename(p), " at ", c("stage 5", "reordered")[i], " estimates")
    entry <- cbind(solution = c("stage5", "reordered")[i], audit(p))
    print(entry)
    rows[[length(rows) + 1L]] <- entry
  }
}
stopifnot(length(rows) == 12L)
write.csv(do.call(rbind, rows), file.path(args[2L], "at-solution.csv"), row.names = FALSE)
