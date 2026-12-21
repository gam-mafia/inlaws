# Run from the package root with the development package installed.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8a/community.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
threads <- as.integer(args[2L])
sim <- rank_three_data()
d <- sim$data
f <- multinomial_logistic_normal(ncol(d$y) - 1L, rank = 3)
form <- multinomial_logistic_normal_formula(y ~ s(x, k = 4, bs = "cr"), f)
time <- system.time({
  fit <- gam(form, family = f, data = d, method = "REML", optimizer = "efs",
             control = gam.control(trace = TRUE, nthreads = threads))
})
print(time)
print(fit$outer.info$conv)
saveRDS(list(fit = fit, time = time, sim = sim), args[1L], compress = FALSE)
stopifnot(identical(fit$outer.info$conv, "full convergence"),
          all(is.finite(coef(fit))), all(is.finite(fit$sp)), length(fit$sp) == 29L)
