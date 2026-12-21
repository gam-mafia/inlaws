# Fit all loadings and the 29 smoothing parameters jointly.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8d/community.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
rank <- as.integer(args[1L])
level <- as.integer(args[2L])
threads <- as.integer(args[3L])
truth <- high_community(rank)
d <- truth$data
f <- multinomial_logistic_normal(29, sigma = 0, rank = rank, sparse_level = level)
form <- multinomial_logistic_normal_formula(y ~ s(x, k = 4, bs = "cr"), f)
time <- system.time({
  fit <- gam(form, family = f, data = d, method = "REML", optimizer = "efs",
             control = gam.control(trace = TRUE, nthreads = threads))
})
print(time)
print(fit$outer.info$conv)
saveRDS(list(fit = fit, time = time, truth = truth), args[4L], compress = FALSE)
stopifnot(fit$outer.info$conv == "full convergence", length(fit$sp) == 29L,
          all(is.finite(coef(fit))), all(is.finite(fit$sp)))
