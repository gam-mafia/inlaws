# Compare separate installations at exactly the same predictor values.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
old <- read.csv(file.path(args[1L], "timings.csv"))
new <- read.csv(file.path(args[2L], "timings.csv"))
stopifnot(nrow(old) == 12L, identical(old$key, new$key))
compare <- function(key) {
  file <- paste0(key, ".rds")
  x <- readRDS(file.path(args[1L], file))
  y <- readRDS(file.path(args[2L], file))
  stopifnot(identical(names(x), names(y)))
  vapply(c("l0", "l1", "l2"), function(k) {
    if (is.null(x[[k]])) return(NA_real_)
    stopifnot(identical(dim(x[[k]]), dim(y[[k]])))
    max(abs(y[[k]] - x[[k]]))
  }, numeric(1L))
}
err <- t(vapply(old$key, compare, numeric(3L)))
tab <- data.frame(old[c("J","rank","order")], before = old$seconds, after = new$seconds,
      speedup = old$seconds / new$seconds, mib_before = old$allocated_mib,
      mib_after = new$allocated_mib, err)
stopifnot(max(err, na.rm = TRUE) < 1e-8)
print(tab, digits = 4)
write.csv(tab, args[3L], row.names = FALSE)
