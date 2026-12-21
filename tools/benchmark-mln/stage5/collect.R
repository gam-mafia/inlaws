# Aggregate one directory of timed fits, limited probes and profiles.
# The resulting CSVs are small and contain no serialized models.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[[1L]]
source("tools/benchmark-mln/stage5/profile.R")
read_process <- function(lines) {
  # Darwin time -l reports bytes. GNU time -v reports KiB.
  line <- grep("maximum resident set size", lines, value = TRUE, ignore.case = TRUE)
  if (length(line) != 1L) return(NULL)
  mac <- !grepl("kbytes", line, fixed = TRUE)
  rss <- if (mac) as.numeric(sub(" .*", "", trimws(line))) / 2^20 else
    as.numeric(sub(".*: *", "", line)) / 1024
  if (mac) {
    t <- scan(text = grep(" real .* user .* sys", lines, value = TRUE),
              what = "", quiet = TRUE)
    elapsed <- as.numeric(t[1L])
    cpu <- sum(as.numeric(t[c(3L, 5L)]))
  } else {
    t <- grep("Elapsed [(]wall clock", lines, value = TRUE)
    parts <- rev(as.numeric(strsplit(sub(".*: ", "", t), ":", fixed = TRUE)[[1L]]))
    elapsed <- sum(parts * 60^(seq_along(parts) - 1L))
    cpu <- sum(as.numeric(sub(".*: ", "", grep("(User|System) time [(]seconds",
                                              lines, value = TRUE))))
  }
  stopifnot(is.finite(rss), rss > 0, is.finite(elapsed), is.finite(cpu))
  data.frame(process_seconds = elapsed, process_cpu = cpu, peak_MiB = rss)
}
results <- profiles <- phases <- checks <- gradients <- list()
for (log in list.files(out, pattern = "-(timed|profile)[.]log$", full.names = TRUE)) {
  stem <- sub("[.]log$", "", log)
  key <- basename(stem)
  x <- strsplit(key, "-", fixed = TRUE)[[1L]]
  lines <- readLines(log, warn = FALSE)
  proc <- read_process(lines)
  if (!any(startsWith(lines, "BEGIN "))) next
  if (is.null(proc)) {
    if (x[5L] != "profile" || !file.exists(paste0(stem, ".coef"))) next
    proc <- data.frame(process_seconds = NA_real_, process_cpu = NA_real_, peak_MiB = NA_real_)
  }
  id <- data.frame(J = as.integer(x[1L]), n = as.integer(x[2L]), model = x[3L],
                   selection = x[4L])
  completed <- file.exists(paste0(stem, ".csv"))
  if (completed) {
    r <- read.csv(paste0(stem, ".csv"), check.names = FALSE)
    stopifnot(nrow(r) == 1L, all(r[names(id)] == id))
    if (r$status == "converged")
      stopifnot(r$n_sp == id$J - 1L, is.finite(r$criterion))
  } else {
    status <- if (file.exists(paste0(stem, ".budget"))) "budget" else
      if (file.exists(paste0(stem, ".short"))) "short" else "interrupted"
    info <- strsplit(grep("^BEGIN ", lines, value = TRUE)[1L], " +")[[1L]]
    r <- data.frame(id, profile = x[5L] == "profile", zero = as.numeric(info[5L]),
                    nlp = as.integer(info[7L]), coefficients = NA, n_sp = NA,
                    seconds = NA, cpu = NA, status, iter = NA, edf = NA,
                    criterion = NA, message = "", warnings = "")
  }
  if (r$status == "budget") {
    lim <- as.numeric(readLines(paste0(stem, ".budget"), n = 1L))
    stopifnot(is.finite(lim), is.finite(proc$process_cpu), proc$process_cpu >= lim - 1)
  }
  # Keep worker errors visible even if the R object was already saved.
  worker_error <- any(grepl("^Error([ :]|$)|^Execution halted", lines)) ||
    (completed && file.exists(paste0(stem, ".exit")))
  r <- cbind(r, proc, trace_fits = sum(grepl("^iter = ", lines)), worker_error)
  if (!r$profile) {
    results[[key]] <- r
    next
  }
  p <- paste0(stem, ".prof")
  if (!file.exists(p)) next
  prof <- summarize_profile(p)
  if (!nrow(prof)) next
  label <- data.frame(id, status = r$status, trace_fits = r$trace_fits, worker_error)
  profiles[[key]] <- cbind(label, prof)
  phases[[key]] <- cbind(label, profile_phases(p))
  err <- NA_real_
  fit_path <- sub("-profile$", "-timed.rds", stem)
  if (r$status == "converged" && file.exists(fit_path)) {
    ref <- readRDS(fit_path)
    target <- c(coef(ref), ref$sp, ref$gcv.ubre)
    value <- readRDS(paste0(stem, ".coef"))
    stopifnot(length(target) == length(value))
    err <- max(abs(value - target))
    stopifnot(is.finite(err), err < 1e-6)
  }
  prefix <- paste0(stem, ".steps")
  steps <- NA_integer_
  if (file.exists(prefix)) {
    a <- read.table(prefix, col.names = c("call", "process_cpu", "process_seconds"))
    steps <- nrow(a)
    stopifnot(all(a$call == seq_len(steps)), all(diff(a$process_cpu) >= 0))
    a$incremental_cpu <- c(NA_real_, diff(a$process_cpu))
    gradients[[key]] <- cbind(id, status = r$status, a)
  }
  checks[[key]] <- data.frame(label, steps, samples = sum(prof$samples),
                              process_cpu = proc$process_cpu, fit_cpu = r$cpu,
                              peak_MiB = proc$peak_MiB,
                              max_abs_difference = err)
}
emit <- function(rows, name) {
  if (length(rows)) write.csv(do.call(rbind, rows), file.path(out, paste0(name, ".csv")),
                              row.names = FALSE, na = "")
}
emit(results, "fits")
emit(profiles, "profiles")
emit(phases, "phases")
emit(checks, "checks")
emit(gradients, "gradients")
metrics <- list()
for (p in list.files(out, pattern = "-metrics[.]csv$", full.names = TRUE)) {
  k <- sub("-metrics[.]csv$", "-timed", basename(p))
  if (is.null(results[[k]]) || results[[k]]$status != "converged") next
  metrics[[k]] <- cbind(results[[k]][c("J", "n", "model", "selection")], read.csv(p))
}
emit(metrics, "metrics")
cat(length(results), "timings,", length(metrics), "scored fits,", length(checks),
    "profiles\n")
