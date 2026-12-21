# Complete fits with one smooth and an unrestricted contrast covariance.
suppressPackageStartupMessages(library("inlaws"))
source("inst/tinytest/helpers-ncv-neighbourhoods.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)

source("tools/benchmark-mln/stage8d/small.R")
high_fit <- function(d, r, level, label, trace = FALSE) {
  cv <- label %in% c("NCV", "QNCV")
  method <- if (cv) label else "REML"
  solver <- if (label == "efs") "efs" else c("outer", "bfgs")
  f <- multinomial_logistic_normal(r, sigma = 0, rank = r, sparse_level = if (level <= 6L) level,
    factor_nodes = if (level > 6L) level,
    anchors = if (cv) letters[2:(r + 1L)], ncv_block_size = 12L,
    ncv_cache = if (label == "NCV") 8 else 0)
  form <- multinomial_logistic_normal_formula(y ~ 1, f)
  form[[1L]] <- y ~ s(x, k = 4)
  nei <- if (cv) grouped_neighbours(nrow(d))
  gam(form, family = f, data = d, method = method, optimizer = solver,
      control = gam.control(trace = trace, nthreads = 2L, ncv.threads = 2L),
      nei = nei)
}

study <- function(r, method, levels = 5:4, n = 30L) {
  d <- high_data(r, n)
  cv <- method %in% c("NCV", "QNCV")
  ref <- NULL
  run <- function(level) {
    message("Rank ", r, " ", method, " level ", level)
    alerts <- character()
    elapsed <- system.time({
      fit <- withCallingHandlers(high_fit(d, r, level, method), warning = function(w) {
        alerts <<- c(alerts, conditionMessage(w))
        invokeRestart("muffleWarning")
      })
    })[["elapsed"]]
    if (level == levels[1L]) ref <<- fit
    stopifnot(identical(fit$family$anchors, ref$family$anchors))
    # Rescore with an independent, positive 9^r product at fixed predictors.
    f <- multinomial_logistic_normal(r, sigma = 0, rank = r,
      anchors = fit$family$anchors + 1L, factor_nodes = 9L)
    f$nthreads <- 2L
    stopifnot(identical(f$loading.map, fit$family$loading.map))
    fine <- f$ll(d$y, NULL, NULL, NULL, f, eta = fitted(fit))$l0
    mass <- multinomial_logistic_normal_log_mass(fit, d$y)
    stopifnot(abs(sum(mass) - fit$l) < 1e-7)
    loss <- NA_real_
    if (cv) {
      rows <- grouped_neighbours(nrow(d))$d
      loss <- -f$ll(d$y[rows, ], NULL, NULL, NULL, f, eta = attr(fit$NCV, "eta.cv"))$l
    }
    V <- multinomial_logistic_normal_covariance(ref)[1L, , ]
    A <- multinomial_logistic_normal_covariance(fit)[1L, , ]
    data.frame(rank = r, method, level, seconds = elapsed,
      convergence = fit$outer.info$conv, iterations = fit$outer.info$iter,
      sp = unname(fit$sp), relative_sp = unname(fit$sp / ref$sp - 1),
      relative_cov = norm(A - V, "F") / norm(V, "F"),
      criterion = as.numeric(fit$gcv.ubre),
      max_logmass = max(abs(fine - mass)), held_out_loss = loss,
      warnings = paste(unique(alerts), collapse = " | "))
  }
  do.call(rbind, lapply(levels, run))
}
if (length(args) == 2L && args[2L] == "stress") {
  for (label in c("NCV", "QNCV")) {
    z <- rbind(study(4L, label, c(5L, 4L, 7L), n = 27L),
               study(5L, label, c(5L, 6L, 7L)))
    write.csv(z, file.path(args[1L], paste0("stress-", label, ".csv")), row.names = FALSE)
  }
  quit(save = "no")
}
fits <- list()
for (r in 4:5) for (method in c("REML", "efs", "NCV", "QNCV")) {
  fits[[length(fits) + 1L]] <- study(r, method)
  write.csv(do.call(rbind, fits), file.path(args[1L], "fits.csv"), row.names = FALSE)
}
