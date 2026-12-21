# Measure allocation volume separately from execution time and peak RSS.
# Rscript --vanilla tools/benchmark-mln/stage6a/allocations.R STAGE5_DIR OUTPUT_DIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, isTRUE(capabilities("profmem")))
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(LC_ALL = "C", OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1)
worker <- "tools/benchmark-mln/stage6a/eval-worker.R"
run <- function(key, method, stage) {
  fit <- file.path(args[1L], paste0(key, "-efs-timed.rds"))
  stem <- file.path(out, paste(key, method, stage, sep = "-"))
  result <- paste0(stem, ".rds")
  profile <- paste0(stem, ".mem")
  message("Profiling allocations in ", basename(stem))
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c("--vanilla", worker, stage, fit, method, FALSE, result, profile)))
  stopifnot(status == 0L)
  # Count numeric allocation records. Page events have no byte count.
  records <- grep("^[0-9]+ ", readLines(profile), value = TRUE)
  bytes <- as.numeric(sub(" .*", "", records))
  stopifnot(length(bytes) > 0L, all(is.finite(bytes)))
  list(value = readRDS(result)$value, bytes = sum(bytes), count = length(bytes))
}
rows <- list()
for (key in c("30-105-mln2", "70-180-mln0")) for (method in c("ncv", "qncv")) {
  ref <- run(key, method, 4L)
  new <- run(key, method, 6L)
  parts <- c("score", "gradient", "Vg", "eta", "deta")
  a <- unlist(ref$value[parts], use.names = FALSE)
  b <- unlist(new$value[parts], use.names = FALSE)
  stopifnot(length(a) > 0L, length(a) == length(b))
  err <- max(abs(b - a))
  stopifnot(is.finite(err), err < 1e-7)
  rows[[length(rows) + 1L]] <- data.frame(
    key, method, reference_count = ref$count, default_count = new$count,
    reference_MiB = ref$bytes / 2^20, default_MiB = new$bytes / 2^20,
    change_pct = 100 * (new$bytes / ref$bytes - 1), max_abs = err)
  rm(ref, new)
  invisible(gc())
}
results <- do.call(rbind, rows)
print(results)
write.csv(results, file.path(out, "allocations.csv"), row.names = FALSE)
