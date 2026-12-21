# Additional control for mixed5. The archived stage 8d dispersion table
# contains the fitted SD and smoothing parameter but no coefficient vector.
# Use the original ll callback and time only through the main fit.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8e/fixture.R")
out <- commandArgs(trailingOnly = TRUE)
stopifnot(length(out) == 1L)
z <- mixed(5L)
f <- z$f
f$postproc <- expression({ object$deviance <- -2 * object$l })
time <- system.time({
  g <- gam(z$form, family = f, data = z$data, method = "REML", optimizer = "efs",
           control = gam.control(trace = TRUE, nthreads = 2L))
})
stopifnot(g$outer.info$conv == "full convergence", is.finite(g$deviance))
print(time)
saveRDS(list(par = coef(g), sp = g$sp, deviance = g$deviance,
             iterations = g$outer.info$iter), out)
