# Combine the comparison outputs and prefix profiles into a compact archive.
# Usage: Rscript --vanilla tools/benchmark-mln/stage6a/summarise.R BENCH_DIR DEST
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
read <- function(dir, name) read.csv(file.path(args[1L], dir, paste0(name, ".csv")))
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")),
                                          row.names = FALSE, na = "")
ref <- read("6", "fits-comparison")
trial <- read("5", "fits-comparison")
stopifnot(isTRUE(all.equal(subset(ref, implementation == "stage5"),
                           subset(trial, implementation == "stage5"))))
fits <- rbind(ref, subset(trial, implementation == "reordered"))
stopifnot(nrow(fits) == 18L)
save_table(fits, "fits-comparison")
save_table(rbind(read("6", "fits-agreement"), read("5", "fits-agreement")), "fits-agreement")
save_table(read("5", "at-solution"), "at-solution")
for (name in c("evaluations", "agreement")) save_table(read("evaluations", name), name)
if (file.exists(file.path(args[1L], "allocations", "allocations.csv"))) {
  alloc <- read("allocations", "allocations")
  stopifnot(nrow(alloc) == 4L, max(alloc$max_abs) < 1e-7)
  save_table(alloc, "allocations")
}
replays <- prefixes <- list()
for (stage in 4:6) {
  folder <- paste0("profile-", stage)
  z <- read(folder, "replay")
  names(z)[grepl("_deletion_pct$", names(z))] <- "deletion_pct"
  replays[[as.character(stage)]] <- cbind(stage, z)
  checks <- subset(read(folder, "checks"), J == 70 & model == "mln0" & selection == "qncv")
  calls <- subset(read(folder, "gradients"), J == 70 & model == "mln0" & selection == "qncv")
  samples <- subset(read(folder, "profiles"), J == 70 & model == "mln0" &
                    selection == "qncv" & category == "deletion_solver_c")
  stopifnot(nrow(checks) == 1L, checks$status == "prefix", !checks$worker_error,
            checks$steps == 3L, nrow(samples) == 1L, nrow(calls) == 3L)
  prefixes[[as.character(stage)]] <- data.frame(
    stage, fit_cpu = checks$fit_cpu, peak_MiB = checks$peak_MiB, samples = checks$samples,
    deletion_pct = samples$pct, second_cpu = calls$incremental_cpu[2L],
    third_cpu = calls$incremental_cpu[3L])
}
save_table(do.call(rbind, replays), "replay")
save_table(do.call(rbind, prefixes), "prefix")
