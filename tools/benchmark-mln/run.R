# Run from the repository root after installing this checkout in R_LIBS.
# Rscript --vanilla tools/benchmark-mln/run.R OUTPUT_DIR [case ...]
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Supply an output directory for logs and measurements")
out <- args[[1L]]
if (!dir.exists(out)) dir.create(out, recursive = TRUE)
cases <- c("fit", "hessian", "medium", "large", "ncv", "sparse")
if (length(args) > 1L) cases <- match.arg(args[-1L], cases, several.ok = TRUE)
worker <- "tools/benchmark-mln/worker.R"
stopifnot(file.exists(worker), dir.exists(out))
Sys.setenv(OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1, VECLIB_MAXIMUM_THREADS = 1,
           LC_ALL = "C")
clock <- "/usr/bin/time"
os <- Sys.info()[["sysname"]]
flag <- if (os == "Darwin") "-l" else if (os == "Linux") "-v"
if (is.null(flag) || !file.exists(clock)) stop("Requires macOS time or GNU time on Linux")
rss <- function(log) {
  lines <- readLines(log)
  if (os == "Darwin") {
    line <- grep("maximum resident set size", lines, value = TRUE)
    bytes <- as.numeric(sub(" .*", "", trimws(line)))
  } else {
    line <- grep("Maximum resident set size", lines, value = TRUE)
    bytes <- as.numeric(sub(".*: *", "", line)) * 1024
  }
  stopifnot(length(bytes) == 1L, is.finite(bytes), bytes > 0)
  bytes / 2^20
}
compare <- function(x, ref) {
  stopifnot(identical(names(x), names(ref)))
  do.call(rbind, lapply(names(x), function(name) {
    a <- x[[name]]
    b <- ref[[name]]
    stopifnot(length(a) > 0L, length(a) == length(b), identical(dim(a), dim(b)))
    data.frame(component = name, max_abs = max(abs(a - b)),
               max_scaled = max(abs(a - b) / (1 + abs(b))))
  }))
}
summary_rows <- errors <- list()
for (case in cases) for (stage in 0:4) {
  key <- paste(case, stage, sep = "-")
  path <- file.path(out, paste0(key, ".rds"))
  log <- file.path(out, paste0(key, ".log"))
  status <- system2(clock, c(flag, shQuote(file.path(R.home("bin"), "Rscript")),
                            "--vanilla", shQuote(worker), stage, case, shQuote(path)),
                    stdout = log, stderr = log)
  if (status != 0L) stop("Benchmark failed. See ", log)
  result <- readRDS(path)
  if (stage == 0L) ref <- result
  err <- compare(result$value, ref$value)
  errors[[key]] <- data.frame(case, stage, err)
  row <- data.frame(case, stage, block_rows = result$block,
                    seconds = result$elapsed, peak_MiB = rss(log),
                    speedup = ref$elapsed / result$elapsed,
                    max_abs = max(err$max_abs), max_scaled = max(err$max_scaled))
  print(row, row.names = FALSE, digits = 5)
  summary_rows[[key]] <- row
  write.csv(do.call(rbind, summary_rows), file.path(out, "summary.csv"), row.names = FALSE)
  write.csv(do.call(rbind, errors), file.path(out, "components.csv"), row.names = FALSE)
  if (row$max_scaled > 1e-7) stop("Numerical comparison failed for ", key)
}
