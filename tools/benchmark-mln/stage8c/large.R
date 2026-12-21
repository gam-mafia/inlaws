# Repeat the 30-category EFS fit through the public constructor.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8a/community.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
threads <- as.integer(args[2L])
d <- rank_three_data()$data
level <- switch(args[3L], product = NULL, nested4 = 4L, nested5 = 5L,
                stop("Expected product, nested4 or nested5"))
f <- multinomial_logistic_normal(29L, rank = 3L, sparse_level = level)
form <- multinomial_logistic_normal_formula(y ~ s(x, k = 4, bs = "cr"), f)
time <- system.time({
  fit <- gam(form, family = f, data = d, method = "REML", optimizer = "efs",
             control = gam.control(trace = TRUE, nthreads = threads))
})
print(time)
print(fit$outer.info$conv)
stopifnot(identical(fit$outer.info$conv, "full convergence"),
          all(is.finite(coef(fit))), all(is.finite(fit$sp)), length(fit$sp) == 29L)
saveRDS(list(fit = fit, time = time), args[1L], compress = FALSE)
