# Run from the package root with the new inlaws installation in R_LIBS.
# Rscript --vanilla tools/benchmark-mln/stage6b/evaluate.R STAGE5_DIR OUTPUT_DIR \
#   [reps] [30|70|case ...] [--full] [--stage=6|--stage=7]
# Example cases: 30-105-mln2-ncv, 70-180-mln0-qncv, 70-180-mln2-qncv.
# Use collect.R after all workers finish. Independent runs may use separate
# output directories. Existing RDS and log pairs are preserved.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L)
out <- args[2L]
extras <- args[-(1:2)]
full <- "--full" %in% extras
stage <- grep("^--stage=", extras, value = TRUE)
stopifnot(length(stage) <= 1L, all(stage %in% c("--stage=6", "--stage=7")))
stages <- if (length(stage)) as.integer(sub("^--stage=", "", stage)) else 6:7
extras <- extras[!extras %in% c("--full", stage)]
reps <- 3L
# Treat bare 30 and 70 as case selectors even when the repetition count is omitted.
if (length(extras) && !extras[1L] %in% c("30", "70") && grepl("^[0-9]+$", extras[1L])) {
  reps <- as.integer(extras[1L])
  extras <- extras[-1L]
}
stopifnot(is.finite(reps), reps > 0L)
cases <- c("30-105-mln2-qncv", "30-105-mln2-ncv", "70-180-mln0-qncv",
           "70-180-mln0-ncv", "70-180-mln1-qncv", "70-180-mln2-qncv")
stopifnot(all(extras %in% c("30", "70", cases)))
use <- if (!length(extras)) seq_along(cases) else
  which(cases %in% extras | substr(cases, 1L, 2L) %in% extras)
worker <- "tools/benchmark-mln/stage6a/eval-worker.R"
os <- Sys.info()[["sysname"]]
stopifnot(file.exists(worker), os %in% c("Darwin", "Linux"), file.exists("/usr/bin/time"))
flag <- if (os == "Darwin") "-l" else "-v"
Sys.setenv(LC_ALL = "C", OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(out))

run <- function(key, r, stage) {
  large <- grepl("^70-180-mln[12]-", key)
  probe <- large && !full
  label <- if (large && full) paste0(key, "-full") else key
  stem <- file.path(out, paste(label, r, stage, sep = "-"))
  result <- paste0(stem, ".rds")
  log <- paste0(stem, ".log")
  if (file.exists(result) && file.exists(log)) {
    message("Preserving ", basename(stem))
    return(invisible(NULL))
  }
  if (file.exists(result) || file.exists(log))
    stop("Incomplete run. Use a fresh directory or move the partial files for ", stem)
  fit <- file.path(args[1L], sub("-q?ncv$", "-efs-timed.rds", key))
  method <- sub("^.*-", "", key)
  stopifnot(file.exists(fit))
  command <- c(file.path(R.home("bin"), "Rscript"), "--vanilla",
               worker, stage, fit, method, probe, result)
  if (probe)
    command <- c("/bin/sh", "-c", 'ulimit -c 0 && ulimit -t 240 && exec "$@"',
                 "stage6b", command)
  message("Running ", basename(stem))
  status <- system2("/usr/bin/time", c(flag, shQuote(command)), stdout = log, stderr = log)
  if (status != 0L || !file.exists(result)) stop("Evaluation failed. See ", log)
}

# Alternate the first implementation across cases and repetitions.
for (r in seq_len(reps)) for (i in use) {
  order <- if ((r + i) %% 2L == 0L) stages else rev(stages)
  for (s in order) run(cases[i], r, s)
}
