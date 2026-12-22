# From the Inlaws checkout run
# Rscript --vanilla tools/long-smoothing/run.R OUTPUT 400 3
args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) {
  stop("Supply an output directory")
}
out <- args[1L]
reps <- if (length(args) >= 2L) as.integer(args[2L]) else 400L
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
stopifnot(
  reps >= 4L,
  workers >= 1L,
  file.exists("tools/long-jackknife-study.R")
)
if (.Platform$OS.type == "windows") {
  workers <- 1L
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
run <- function(name, cores = 1L) {
  message("Running ", name)
  path <- file.path(here, paste0(name, ".R"))
  status <- system2(
    file.path(R.home("bin"), "Rscript"),
    c("--vanilla", shQuote(path), shQuote(out), reps, cores)
  )
  if (status != 0L) stop(name, " failed")
}
run("verify")
run("check")
run("native", workers)
run("profiles", workers)
run("target", workers)
run("bb")
run("sensitivity", workers)
run("summary")
if (any(read.csv(file.path(out, "selection.csv"))$linear_native)) {
  run("plot")
}
