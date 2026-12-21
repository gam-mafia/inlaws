# Compare the stage 8b adapter with the package using identical fitted
# predictors and nominal sparse rules. Rprofmem records allocations, not RSS.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8b/integrate.R")
source("tools/benchmark-mln/stage8b/sparse.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, capabilities("profmem"))
g <- readRDS(args[1L])$fit
base <- g$family
base$nthreads <- 2L
run <- function(evaluate, f, ix, order) {
  y <- g$y[ix, , drop = FALSE]
  eta <- fitted(g)[ix, , drop = FALSE]
  path <- tempfile()
  on.exit(unlink(path))
  invisible(gc())
  Rprofmem(path, threshold = 65536L)
  z <- tryCatch(evaluate(y, eta, NULL, f, order), finally = Rprofmem(NULL))
  lines <- grep("^[0-9]+", readLines(path), value = TRUE)
  bytes <- as.numeric(sub(" .*", "", lines))
  scratch <- max(bytes[grepl(".mln_factor_shift", lines, fixed = TRUE)])
  list(z = z, scratch = scratch / 2^20, allocated = sum(bytes) / 2^20)
}
study <- function(level) {
  f <- base
  f$sparse_level <- level
  f$sparse.grid <- getFromNamespace(".mln_sparse_rule", "inlaws")(level)
  old <- mln_integrator(mln_sparse_rule(3L, level, nested = TRUE))
  new <- getFromNamespace(".mln_deriv", "inlaws")
  compare <- function(order) {
    ix <- if (order < 2L) seq_len(nrow(g$y)) else c(38L, 71L, 27L)
    ref <- run(old, base, ix, order)
    fit <- run(new, f, ix, order)
    fields <- paste0("l", 0:order)
    delta <- max(abs(unlist(ref$z[fields]) - unlist(fit$z[fields])))
    stopifnot(is.finite(delta), delta < 1e-8)
    data.frame(level, order, n = length(ix), max_abs = delta,
               old_shift_mib = ref$scratch, new_shift_mib = fit$scratch,
               old_alloc_mib = ref$allocated, new_alloc_mib = fit$allocated)
  }
  do.call(rbind, lapply(0:3, compare))
}
tab <- do.call(rbind, lapply(4:5, study))
print(tab)
write.csv(tab, file.path(args[2L], "profile.csv"), row.names = FALSE)
