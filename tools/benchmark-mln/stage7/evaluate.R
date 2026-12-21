# Run from the package root with the current installation in R_LIBS.
# Rscript --vanilla tools/benchmark-mln/stage7/evaluate.R STAGE5_DIR OUTPUT_DIR \
#   [reps] [30|70] [mln0|mln1|mln2] [reml|ncv|qncv] [--threads=1,2,4]
# Instead of filters, supply one or more full keys, e.g. 30-105-mln2-ncv.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L)
out <- args[2L]
extras <- args[-(1:2)]
opt <- grep("^--threads=", extras, value = TRUE)
stopifnot(length(opt) <= 1L, all(grepl("^--threads=[1-9][0-9]*(,[1-9][0-9]*)*$", opt)))
threads <- if (length(opt)) as.integer(strsplit(sub("^--threads=", "", opt), ",")[[1L]]) else
  c(1L, 2L, 4L)
stopifnot(all(threads > 0L), !anyDuplicated(threads))
extras <- extras[!extras %in% opt]
reps <- 3L
if (length(extras) && !extras[1L] %in% c("30", "70") && grepl("^[0-9]+$", extras[1L])) {
  reps <- as.integer(extras[1L])
  extras <- extras[-1L]
}
size <- c("30", "70")
model <- paste0("mln", 0:2)
method <- c("reml", "ncv", "qncv")
grid <- expand.grid(model = model, size = size, method = method, stringsAsFactors = FALSE)
keys <- with(grid, paste(ifelse(size == "30", "30-105", "70-180"), model, method, sep = "-"))
if (!length(extras)) {
  keys <- keys[grid$method == "reml" | (grid$size == "30" & grid$model == "mln2")]
} else if (all(extras %in% keys)) {
  keys <- unique(extras)
} else {
  stopifnot(all(extras %in% c(size, model, method)))
  select <- function(x) !any(x %in% extras) | x %in% extras
  keys <- keys[select(grid$size) & select(grid$model) & select(grid$method)]
}
worker <- "tools/benchmark-mln/stage7/eval-worker.R"
os <- Sys.info()[["sysname"]]
stopifnot(reps > 0L, length(keys) > 0L, file.exists(worker),
          os %in% c("Darwin", "Linux"), file.exists("/usr/bin/time"))
flag <- if (os == "Darwin") "-l" else "-v"
Sys.setenv(LC_ALL = "C", OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1, MKL_NUM_THREADS = 1)
dir.create(out, showWarnings = FALSE, recursive = TRUE)
stopifnot(dir.exists(out))
run <- function(key, r, count) {
  stem <- file.path(out, paste(key, r, count, sep = "-"))
  result <- paste0(stem, ".rds")
  log <- paste0(stem, ".log")
  if (file.exists(result) && file.exists(log)) {
    message("Preserving ", basename(stem))
    return(invisible(NULL))
  }
  if (file.exists(result) || file.exists(log)) stop("Incomplete run for ", stem)
  fit <- file.path(args[1L], paste0(sub("-[^-]+$", "", key), "-efs-timed.rds"))
  stopifnot(file.exists(fit))
  command <- c(file.path(R.home("bin"), "Rscript"), "--vanilla", worker, count, fit,
               sub("^.*-", "", key), result)
  message("Running ", basename(stem))
  status <- system2("/usr/bin/time", c(flag, shQuote(command)), stdout = log, stderr = log)
  if (status != 0L || !file.exists(result)) stop("Evaluation failed. See ", log)
}
# Rotate the order of the thread counts between cases and repetitions.
for (r in seq_len(reps)) for (i in seq_along(keys)) {
  order <- (seq_along(threads) + r + i - 3L) %% length(threads) + 1L
  for (j in order) run(keys[i], r, threads[j])
}
