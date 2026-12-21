# Measure the time spent on post-processing in a complete EFS fit.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
source(file.path(args[1L], "fixture.R"))
z <- mixed(as.integer(args[2L]))
prefix <- args[3L]
timing <- new.env(parent = emptyenv())
timed <- function(fn, key) {
  force(fn)
  force(key)
  function(...) {
    before <- proc.time()[["elapsed"]]
    result <- fn(...)
    timing[[key]] <- proc.time()[["elapsed"]] - before
    message(key, " time = ", timing[[key]])
    result
  }
}
f <- z$f
f$null.deviance <- timed(f$null.deviance, "null")
f$check.integration <- timed(f$check.integration, "accuracy")
time <- system.time({
  g <- gam(z$form, family = f, data = z$data, method = "REML", optimizer = "efs",
           control = gam.control(trace = TRUE, nthreads = 2L))
})[["elapsed"]]
stopifnot(g$outer.info$conv == "full convergence", is.finite(g$null.deviance))
result <- list(seconds = time, null = timing$null, accuracy = timing$accuracy,
               par = coef(g), sp = g$sp, deviance = deviance(g), null_deviance = g$null.deviance)
print(result[c("seconds", "null", "accuracy", "sp", "deviance", "null_deviance")])
saveRDS(result, paste0(prefix, ".rds"))
