# From the package root, with the current inlaws installation in R_LIBS:
# Rscript --vanilla tools/benchmark-mln/stage6a/evaluate.R STAGE5_DIR OUTPUT_DIR [repetitions]
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:4)
reps <- if (length(args) >= 3L) as.integer(args[3L]) else 3L
collect_only <- length(args) == 4L
if (collect_only) stopifnot(args[4L] == "collect")
stopifnot(is.finite(reps), reps > 0)
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
cases <- data.frame(fit = c(rep("30-105-mln2", 2L), rep("70-180-mln0", 2L),
                            "70-180-mln1", "70-180-mln2"),
                    method = c(rep(c("qncv", "ncv"), 2L), "qncv", "qncv"),
                    subset = c(rep(FALSE, 4L), TRUE, TRUE))
Sys.setenv(LC_ALL = "C", OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1)
os <- Sys.info()[["sysname"]]
stopifnot(os %in% c("Darwin", "Linux"), file.exists("/usr/bin/time"))
flag <- if (os == "Darwin") "-l" else "-v"
rss <- function(log) {
  lines <- readLines(log)
  line <- grep("maximum resident set size", lines, ignore.case = TRUE, value = TRUE)
  bytes <- if (os == "Darwin") as.numeric(sub(" .*", "", trimws(line))) else
    as.numeric(sub(".*: *", "", line)) * 1024
  stopifnot(length(bytes) == 1L, is.finite(bytes), bytes > 0)
  bytes / 2^20
}

compare <- function(x, ref) {
  stopifnot(identical(names(x), names(ref)))
  difference <- function(a, b) {
    stopifnot(length(a) > 0L, length(a) == length(b), identical(dim(a), dim(b)))
    if (is.list(a)) return(apply(mapply(difference, a, b), 1L, max))
    c(max_abs = max(abs(a - b)), max_scaled = max(abs(a - b) / (1 + abs(b))))
  }
  errors <- t(mapply(difference, x, ref))
  stopifnot(all(is.finite(errors)), max(errors[, "max_scaled"]) < 1e-7)
  data.frame(component = rownames(errors), errors, row.names = NULL)
}

# Only the two large factor probes restrict deletion and prediction rows.
# The likelihood and Hessian derivatives always use the full data.
run <- function(i, stage, stem) {
  fit <- file.path(args[1L], paste0(cases$fit[i], "-efs-timed.rds"))
  stopifnot(file.exists(fit))
  log <- paste0(stem, ".log")
  command <- c(file.path(R.home("bin"), "Rscript"), "--vanilla",
               "tools/benchmark-mln/stage6a/eval-worker.R", stage, fit,
               cases$method[i], cases$subset[i], paste0(stem, ".rds"))
  if (cases$subset[i])
    command <- c("/bin/sh", "-c", 'ulimit -c 0 && ulimit -t 240 && exec "$@"',
                 "stage6a", command)
  message("Running ", basename(stem))
  status <- system2("/usr/bin/time", c(flag, shQuote(command)), stdout = log, stderr = log)
  if (status != 0L) stop("Evaluation failed. See ", log)
}

# Alternate the reference and reordered implementations. The ordered
# kernel was added afterwards, so run it in its own series. Append
# "collect" after the repetition count to recheck existing results only.
if (!collect_only) for (batch in 1:2) for (r in seq_len(reps)) for (i in seq_len(nrow(cases))) {
  key <- paste(cases$fit[i], cases$method[i], sep = "-")
  stages <- if (batch == 2L) 6L else if ((r + i) %% 2L == 0L) 4:5 else 5:4
  for (stage in stages) run(i, stage, file.path(out, paste(key, r, stage, sep = "-")))
}

timing <- errors <- list()
for (r in seq_len(reps)) for (i in seq_len(nrow(cases))) {
  key <- paste(cases$fit[i], cases$method[i], sep = "-")
  path <- file.path(out, paste(key, r, 4:6, sep = "-"))
  trio <- lapply(paste0(path, ".rds"), readRDS)
  tab <- do.call(rbind, lapply(trio, "[[", "stats"))
  stopifnot(all(tab$stage == 4:6), all(tab[1L, 1:7] == tab[2L, 1:7]),
            all(tab[1L, 1:7] == tab[3L, 1:7]))
  tab$peak_MiB <- vapply(paste0(path, ".log"), rss, numeric(1L))
  tab$replicate <- r
  timing[[length(timing) + 1L]] <- tab
  for (j in 2:3) {
    err <- compare(trio[[j]]$value, trio[[1L]]$value)
    errors[[length(errors) + 1L]] <- data.frame(case = key, replicate = r,
                                                stage = 3L + j, err)
  }
  rm(trio)
  invisible(gc())
}
write.csv(do.call(rbind, timing), file.path(out, "evaluations.csv"), row.names = FALSE)
write.csv(do.call(rbind, errors), file.path(out, "agreement.csv"), row.names = FALSE)
