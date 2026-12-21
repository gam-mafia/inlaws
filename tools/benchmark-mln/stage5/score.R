# Score saved fits in a separate process. Keep model assessment out of
# the time and resident memory measurements for fitting.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
out <- args[1L]
source("tools/benchmark-mln/stage5/community.R")
source("tools/benchmark-mln/stage5/accuracy.R")
for (p in list.files(out, pattern = "-timed[.]rds$", full.names = TRUE)) {
  key <- sub("-timed[.]rds$", "", p)
  score <- paste0(key, "-metrics.csv")
  log <- paste0(key, "-timed.log")
  # time writes its summary when the worker has closed the complete file.
  if (!file.exists(log) || !any(grepl("resident set size", readLines(log, warn = FALSE),
                                      ignore.case = TRUE))) next
  existing <- if (file.exists(score) && file.mtime(score) > file.mtime(p)) read.csv(score)
  if ("smooth_coverage" %in% names(existing)) next
  meta <- read.csv(paste0(key, "-timed.csv"))
  if (meta$status != "converged") next
  path <- file.path(out, paste0("truth-", meta$J, "-", meta$n, ".rds"))
  if (!file.exists(path)) {
    sim <- community(meta$J, meta$n)
    sim$prob <- reference_prob(sim)
    saveRDS(sim, path)
  } else {
    sim <- readRDS(path)
  }
  cat("Scoring", basename(key), "\n")
  fit <- readRDS(p)
  stopifnot(isTRUE(all.equal(unname(fit$y), unname(sim$train$y), check.attributes = FALSE)))
  stopifnot(all(is.finite(fit$Vp)), max(abs(predict(fit, type = "link") - fitted(fit))) < 1e-7,
            is.finite(fit$null.deviance), abs(fit$l - as.numeric(logLik(fit))) < 1e-6)
  metrics <- if (is.null(existing)) c(accuracy(fit, sim, meta$model),
                                      mass_sensitivity(fit, sim)) else unlist(existing)
  metrics <- c(metrics, curve_accuracy(fit, sim, meta$model))
  write.csv(as.data.frame(as.list(metrics)), score, row.names = FALSE)
  rm(fit)
}
