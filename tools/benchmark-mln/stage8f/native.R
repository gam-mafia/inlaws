# Optional macOS call-stack sample. Only sample this dedicated R process.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8f/inputs.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, args[1L] %in% c("zero", "mixed"),
          file.exists("/usr/bin/sample"))
mixed <- args[1L] == "mixed"
ns <- asNamespace("inlaws")
d <- inputs(30L, 5L, mixed, 1L)
run <- function() ns$.mln_deriv(d$y, d$eta, NULL, d$family, 2L)
ref <- run()
out <- tempfile(fileext = ".txt")
system2("/usr/bin/sample", c(Sys.getpid(), "8", "1", "-file", shQuote(out)), wait = FALSE)
t <- proc.time()[["elapsed"]]
while (proc.time()[["elapsed"]] - t < 10) {
  stopifnot(identical(run(), ref, num.eq = FALSE))
}
stopifnot(file.exists(out))
# Summarise only leaf counts. Keep raw stack traces outside the package.
sample_table <- function(path) {
  lines <- readLines(path, warn = FALSE)
  threads <- grep("^ +[0-9]+ Thread_", lines, value = TRUE)
  from <- grep("^Sort by top of stack", lines)
  to <- grep("^Binary Images:", lines)
  stopifnot(length(threads) == 1L, length(from) == 1L, length(to) == 1L, from < to)
  total <- as.integer(sub(" .*", "", trimws(threads)))
  leaves <- trimws(lines[seq.int(from + 1L, to - 1L)])
  leaves <- grep(" [0-9]+$", leaves, value = TRUE)
  counts <- as.integer(sub(".* +", "", leaves))
  # Include dynamic linker stubs in the corresponding math-library entry.
  fun <- sub("  +[(]in .*", "", sub("^DYLD-STUB[$][$]", "", leaves))
  keys <- c("exp", "log1p", "log", "inner", "factor_hessian", "RunGenCollect")
  n <- vapply(keys, function(k) sum(counts[fun == k]), integer(1L))
  stopifnot(sum(n) <= total, n["factor_hessian"] > 0)
  n <- c(n, other = total - sum(n))
  data.frame(routine = names(n), count = unname(n), total, percent = unname(n) * 100 / total)
}
counts <- sample_table(out)
unlink(out)
write.csv(counts, args[2L], row.names = FALSE)
