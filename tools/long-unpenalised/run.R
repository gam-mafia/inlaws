# Rscript --vanilla tools/long-unpenalised/run.R OUTPUT 2000 4 5000
args <- commandArgs(TRUE)
if (!length(args)) {
  stop("Supply an output directory")
}
out <- args[1L]
reps <- if (length(args) >= 2L) as.integer(args[2L]) else 2000L
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
extended <- if (length(args) >= 4L) {
  as.integer(args[4L])
} else if (length(args) == 1L) {
  5000L
} else {
  reps
}
stopifnot(
  reps >= 10L,
  workers >= 1L,
  extended >= reps,
  file.exists("DESCRIPTION")
)
if (length(list.files(out, pattern = "^(fits|case)_.*[.]rds$"))) {
  stop("Use a fresh output directory")
}
dir.create(out, recursive = TRUE, showWarnings = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
for (name in c(
  "fit",
  "check",
  "reference",
  "summary",
  "known",
  "replay",
  "plot"
)) {
  path <- file.path(here, paste0(name, ".R"))
  message("Running ", name)
  cmd <- c("--vanilla", shQuote(path), shQuote(out))
  if (name == "fit") {
    cmd <- c(cmd, reps, workers, extended)
  }
  status <- system2(file.path(R.home("bin"), "Rscript"), cmd)
  if (status != 0L) stop(name, " failed")
}
