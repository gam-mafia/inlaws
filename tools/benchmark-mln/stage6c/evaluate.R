# Run from the package root with the new inlaws installation in R_LIBS.
# Rscript --vanilla tools/benchmark-mln/stage6c/evaluate.R STAGE5_DIR OUTPUT_DIR \
#   [reps] [30|70|30-105-mln0 ...] [--stage=7|--stage=8]
# By default run three pairs for every selected case.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L)
out <- args[2L]
extras <- args[-(1:2)]
stage <- grep("^--stage=", extras, value = TRUE)
stopifnot(length(stage) <= 1L, all(stage %in% c("--stage=7", "--stage=8")))
stages <- if (length(stage)) as.integer(sub("^--stage=", "", stage)) else 7:8
extras <- extras[!extras %in% stage]
cases <- c(paste0("30-105-mln", 0:2), paste0("70-180-mln", 0:2))
reps <- rep(3L, length(cases))
if (length(extras) && !extras[1L] %in% c("30", "70") && grepl("^[0-9]+$", extras[1L])) {
  reps[] <- as.integer(extras[1L])
  extras <- extras[-1L]
}
stopifnot(all(reps > 0L), all(extras %in% c("30", "70", cases)))
use <- if (!length(extras)) seq_along(cases) else
  which(cases %in% extras | substr(cases, 1L, 2L) %in% extras)

worker <- "tools/benchmark-mln/stage6c/eval-worker.R"
os <- Sys.info()[["sysname"]]
stopifnot(file.exists(worker), os %in% c("Darwin", "Linux"), file.exists("/usr/bin/time"))
flag <- if (os == "Darwin") "-l" else "-v"
Sys.setenv(LC_ALL = "C", OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(out))
run <- function(key, r, stage) {
  stem <- file.path(out, paste(key, r, stage, sep = "-"))
  result <- paste0(stem, ".rds")
  log <- paste0(stem, ".log")
  if (file.exists(result) && file.exists(log)) {
    message("Preserving ", basename(stem))
    return(invisible(NULL))
  }
  if (file.exists(result) || file.exists(log)) stop("Incomplete run for ", stem)
  fit <- file.path(args[1L], paste0(key, "-efs-timed.rds"))
  stopifnot(file.exists(fit))
  command <- c(file.path(R.home("bin"), "Rscript"), "--vanilla", worker, stage, fit, result)
  message("Running ", basename(stem))
  status <- system2("/usr/bin/time", c(flag, shQuote(command)), stdout = log, stderr = log)
  if (status != 0L || !file.exists(result)) stop("Evaluation failed. See ", log)
}
# Alternate which implementation runs first across cases and repetitions.
for (r in seq_len(max(reps[use]))) for (i in use[reps[use] >= r]) {
  order <- if ((r + i) %% 2L == 0L) stages else rev(stages)
  for (s in order) run(cases[i], r, s)
}
