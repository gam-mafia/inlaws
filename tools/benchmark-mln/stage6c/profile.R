# Run separately from the CPU and RSS benchmarks.
# Rscript --vanilla tools/benchmark-mln/stage6c/profile.R STAGE5_DIR OUTPUT_DIR
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, isTRUE(capabilities("profmem")))
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
Sys.setenv(LC_ALL = "C", OMP_NUM_THREADS = 1, OPENBLAS_NUM_THREADS = 1,
           VECLIB_MAXIMUM_THREADS = 1)
source("tools/benchmark-mln/stage5/profile.R")
source("tools/benchmark-mln/stage6c/differences.R")
worker <- "tools/benchmark-mln/stage6c/eval-worker.R"
run <- function(key, stage) {
  fit <- file.path(args[1L], paste0(key, "-efs-timed.rds"))
  stem <- file.path(out, paste(key, stage, sep = "-"))
  result <- paste0(stem, ".rds")
  message("Profiling ", basename(stem))
  status <- system2(file.path(R.home("bin"), "Rscript"),
                    shQuote(c("--vanilla", worker, stage, fit, result, stem)))
  stopifnot(status == 0L)
  lines <- grep("^[0-9]+ ", readLines(paste0(stem, ".mem")), value = TRUE)
  bytes <- as.numeric(sub(" .*", "", lines))
  stopifnot(length(bytes) > 0L, all(is.finite(bytes)))
  tab <- summarize_profile(paste0(stem, ".prof"))
  list(value = readRDS(result)$value, mib = sum(bytes) / 2^20,
       samples = if (nrow(tab)) data.frame(case = key, stage = stage, tab))
}

allocations <- samples <- list()
for (key in c(paste0("30-105-mln", 0:2), paste0("70-180-mln", 0:2))) {
  packed <- run(key, 7L)
  direct <- run(key, 8L)
  err <- differences(packed$value, direct$value)
  stopifnot(max(err$max_scaled) < 1e-7)
  allocations[[key]] <- data.frame(case = key, allocated_MiB_6b = packed$mib,
    allocated_MiB_6c = direct$mib, change_pct = 100 * (direct$mib / packed$mib - 1),
    max_abs = max(err$max_abs))
  samples[[key]] <- rbind(packed$samples, direct$samples)
}
write.csv(do.call(rbind, allocations), file.path(out, "allocations.csv"), row.names = FALSE)
write.csv(do.call(rbind, samples), file.path(out, "profiles.csv"), row.names = FALSE)
print(do.call(rbind, allocations), row.names = FALSE)
