# Sensitivity to starting values. Compare likelihoods and covariance
# matrices because several loading representations can be equivalent.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8d/small.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L || (length(args) == 2L && args[2L] == "no-pilot"))
experiment <- function(i) {
  r <- 4L + (i %% 2L)
  d <- high_data(r, n = 48L, seed = 267L + i, N = if (i <= 6L) 400L else 35L)
  d$w <- rep(c(0.7, 1, 1.1, 0), 12L)
  d$o <- 0.1 * d$x
  f <- multinomial_logistic_normal(r, rank = r, sigma = 0, sparse_level = 5L)
  if (length(args) == 2L) {
    stopifnot(isTRUE(f$efs.pilot))
    f$efs.pilot <- FALSE
  }
  form <- multinomial_logistic_normal_formula(y ~ 1, f)
  form[[1L]] <- y ~ s(x, k = 4) + offset(o)
  warnings <- character()
  fit <- withCallingHandlers(gam(form, family = f, data = d, weights = w, method = "REML",
       optimizer = "efs", control = gam.control(nthreads = 2L)), warning = function(w) {
         warnings <<- c(warnings, conditionMessage(w))
         invokeRestart("muffleWarning")
       })
  list(coefficients = coef(fit), deviance = fit$deviance, sp = unname(fit$sp),
       covariance = multinomial_logistic_normal_covariance(fit)[1, , ],
       convergence = fit$outer.info$conv, warnings = warnings)
}
z <- list()
for (i in seq_len(12L)) {
  z[[i]] <- experiment(i)
  message(i, " ", z[[i]]$convergence, " ", z[[i]]$deviance)
  saveRDS(z, args[1L])
}
