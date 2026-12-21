# Rscript --vanilla tools/benchmark-mln/stage6b/summarise.R BENCH_DIR OUTPUT_DIR
# Gather the measured data used by the report. No model objects are copied.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
dir.create(args[2L], showWarnings = FALSE, recursive = TRUE)
read <- function(dir, name) read.csv(file.path(args[1L], dir, paste0(name, ".csv")))
save_table <- function(x, name) {
  write.csv(x, file.path(args[2L], paste0(name, ".csv")), row.names = FALSE)
}

for (name in c("summary", "evaluations", "agreement")) {
  ordinary <- read("default", name)
  large <- read("out-large", name)
  stopifnot(length(unique(ordinary$case)) == 6L, length(unique(large$case)) == 2L)
  if (name == "evaluations") {
    # The cache experiment reuses the 70-category stage 6a reference runs.
    large <- subset(large, stage == 7L)
    stopifnot(!anyNA(ordinary$reused), !anyNA(large$reused))
  }
  save_table(rbind(cbind(budget = "default", ordinary), cbind(budget = "640", large)), name)
}
prof <- do.call(rbind, lapply(6:7, function(stage) {
  z <- read(file.path("profile", stage), "replay")
  z$block <- as.character(z$block)
  cbind(stage, z)
}))
stopifnot(nrow(prof) == 4L, max(prof$max_abs_difference) < 1e-7)
save_table(prof, "replay")
alloc <- read("allocations", "allocations")
stopifnot(nrow(alloc) == 4L, max(alloc$max_abs) < 1e-7)
save_table(alloc, "allocations")
fits <- read("fits", "fits-comparison")
err <- read("fits", "fits-agreement")
stopifnot(nrow(fits) == 4L, nrow(err) == 28L, all(is.finite(err$max_abs)),
          max(err$max_scaled) < 1e-7)
save_table(fits, "fits-comparison")
save_table(err, "fits-agreement")
