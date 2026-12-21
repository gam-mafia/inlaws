# Rscript --vanilla tools/benchmark-mln/stage6b/allocations.R STAGE5_DIR OUTPUT_DIR
# Two separate Rprofmem traces per run. Timed runs use no instrumentation.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, isTRUE(capabilities("profmem")))
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(LC_ALL = "C", OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1)
worker <- "tools/benchmark-mln/stage6a/eval-worker.R"
mib <- function(path) {
  lines <- grep("^[0-9]+ ", readLines(path), value = TRUE)
  bytes <- as.numeric(sub(" .*", "", lines))
  stopifnot(length(bytes) > 0L, all(is.finite(bytes)))
  sum(bytes) / 2^20
}
run <- function(key, stage) {
  fit <- file.path(args[1L], paste0(key, "-efs-timed.rds"))
  stem <- file.path(out, paste(key, stage, sep = "-"))
  result <- paste0(stem, ".rds")
  cv <- paste0(stem, "-cv.mem")
  gh <- paste0(stem, "-likelihood.mem")
  message("Profiling allocations in ", basename(stem))
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c("--vanilla", worker, stage, fit, "qncv", FALSE, result, cv, gh)))
  stopifnot(status == 0L)
  list(value = readRDS(result)$value, gh = mib(gh), cv = mib(cv))
}
cases <- c("30-105-mln2", "70-180-mln0", "70-180-mln1", "70-180-mln2")
rows <- list()
for (key in cases) {
  ref <- run(key, 6L)
  new <- run(key, 7L)
  difference <- function(a, b) {
    if (is.list(a)) return(max(mapply(difference, a, b)))
    stopifnot(length(a) > 0, length(a) == length(b), identical(dim(a), dim(b)))
    max(abs(b - a))
  }
  err <- difference(ref$value, new$value)
  stopifnot(is.finite(err), err < 1e-7)
  rows[[key]] <- data.frame(
    key, likelihood_6a = ref$gh, likelihood_6b = new$gh, cv_6a = ref$cv, cv_6b = new$cv,
    total_6a = ref$gh + ref$cv, total_6b = new$gh + new$cv,
    change_pct = 100 * ((new$gh + new$cv) / (ref$gh + ref$cv) - 1), max_abs = err)
  print(rows[[key]])
  write.csv(do.call(rbind, rows), file.path(out, "allocations.csv"), row.names = FALSE)
  rm(ref, new)
  invisible(gc())
}
