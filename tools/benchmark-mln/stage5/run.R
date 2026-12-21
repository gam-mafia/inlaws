# Run from the repository root with this checkout installed in R_LIBS.
# Rscript --vanilla tools/benchmark-mln/stage5/run.R out timed [case ...]
# A case is e.g. 30-105-mln1-ncv. See README.md for the default cases.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L)
out <- args[1L]
mode <- match.arg(args[2L], c("timed", "profile"))
dir.create(out, showWarnings = FALSE, recursive = TRUE)
out <- normalizePath(out, mustWork = TRUE)
models <- c("multinomial", "dirmult", "mln0", "mln1", "mln2")
methods <- c("efs", "bfgs", "ncv", "qncv")
grid <- expand.grid(model = models, select = methods,
                    data = c("30-105", "70-180"), stringsAsFactors = FALSE)
keys <- with(grid, paste(data, model, select, sep = "-"))
if (length(args) > 2L) {
  stopifnot(all(args[-(1:2)] %in% keys))
  keys <- unique(args[-(1:2)])
} else if (mode == "timed") {
  keys <- keys[startsWith(keys, "30-")]
} else {
  keys <- c("30-105-multinomial-efs", "30-105-dirmult-efs",
            "30-105-mln0-efs", "30-105-mln1-efs", "30-105-mln2-efs",
            "30-105-mln0-bfgs", "30-105-mln0-qncv", "30-105-mln1-ncv",
            "30-105-mln2-qncv", "70-180-mln0-ncv", "70-180-mln1-ncv",
            "70-180-multinomial-bfgs", "30-105-dirmult-ncv")
}
os <- Sys.info()[["sysname"]]
stopifnot(os %in% c("Darwin", "Linux"), file.exists("/usr/bin/time"))
flag <- if (os == "Darwin") "-l" else "-v"
Sys.setenv(LC_ALL = "C", VECLIB_MAXIMUM_THREADS = 1, OMP_NUM_THREADS = 1,
           OPENBLAS_NUM_THREADS = 1)
budget <- as.numeric(Sys.getenv("MLN_CPU_SECONDS", if (mode == "timed") "Inf" else "100"))
stopifnot(length(budget) == 1L, !is.na(budget), budget > 0, budget == floor(budget))
failed <- character()
for (key in keys) {
  fields <- strsplit(key, "-", fixed = TRUE)[[1L]]
  stem <- file.path(out, paste0(key, "-", mode))
  log <- paste0(stem, ".log")
  if (file.exists(log)) {
    message("Preserving existing run ", log)
    next
  }
  lim <- if (mode == "profile" && fields[4L] == "efs" && fields[1L] == "30") Inf else budget
  # The limit applies to the single worker's CPU time including startup.
  # exec lets time report the child's high-water mark, even after a limit.
  shell <- if (is.finite(lim))
    sprintf('ulimit -c 0 && ulimit -t %.0f && exec "$@"', lim) else 'exec "$@"'
  command <- c("/bin/sh", "-c", shell, "stage5", file.path(R.home("bin"), "Rscript"),
               "--vanilla", "tools/benchmark-mln/stage5/fit.R", out, fields, mode)
  message("Running ", basename(stem))
  status <- system2("/usr/bin/time", c(flag, shQuote(command)), stdout = log, stderr = log)
  if (status != 0L) {
    lines <- readLines(log, warn = FALSE)
    writeLines(as.character(status), paste0(stem, ".exit"))
    # Linux may send SIGKILL when the hard and soft limits coincide.
    # Require GNU time's recorded CPU use in that case to distinguish
    # a limit from a process killed for some other reason.
    hard_limit <- FALSE
    if (os == "Linux" && is.finite(lim) && status == 137L) {
      times <- grep("(User|System) time [(]seconds", lines, value = TRUE)
      used <- sum(as.numeric(sub(".*: ", "", times)))
      hard_limit <- length(times) == 2L && is.finite(used) && used >= lim - 0.1
    }
    hit_limit <- is.finite(lim) && !file.exists(paste0(stem, ".csv")) &&
      (hard_limit || status == 152L ||
       any(grepl("signal 24($|[^0-9])|CPU time limit exceeded", lines)))
    if (hit_limit) {
      writeLines(as.character(lim), paste0(stem, ".budget"))
      message("CPU limit reached. See ", log)
    } else {
      failed <- c(failed, key)
      message("Worker stopped unexpectedly. See ", log)
    }
  }
}
if (length(failed)) stop("Worker failure in ", paste(failed, collapse = ", "))
