source("tools/benchmark-mln/stage8b/setup.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
fits <- lapply(1:3, function(i) {
  message("Repetition ", i)
  z <- mln_fit_study()
  z$run <- i
  z
})
raw <- do.call(rbind, fits)
write.csv(raw, file.path(out, "repeated-fits.csv"), row.names = FALSE)
# Report median time only when all numerical and convergence results agree.
check <- function(x) x[setdiff(names(x), c("seconds", "run"))]
for (x in fits[-1L]) stopifnot(isTRUE(all.equal(check(x), check(fits[[1L]]), tolerance = 1e-10)))
tab <- check(fits[[1L]])
tab$seconds <- apply(vapply(fits, "[[", numeric(nrow(tab)), "seconds"), 1L, median)
print(tab[, c("method", "order", "seconds", "convergence", "relative_sp", "relative_cov")])
write.csv(tab, file.path(out, "fits.csv"), row.names = FALSE)
