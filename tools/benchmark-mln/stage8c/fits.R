# Complete small fits with the same model for each integration rule.
source("tools/benchmark-mln/stage8b/fits.R")
source("inst/tinytest/helpers-ncv-neighbourhoods.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
d <- mln_fit_data()
nei <- grouped_neighbours(nrow(d))
covariance <- function(fit) multinomial_logistic_normal_covariance(fit)[1L, , ]
study <- function(label) {
  cv <- label %in% c("NCV", "QNCV")
  method <- if (cv) label else "REML"
  solver <- if (label == "efs") "efs" else c("outer", "bfgs")
  ref <- NULL
  run <- function(key) {
    message(label, " ", key)
    level <- switch(key, nested4 = 4L, nested5 = 5L)
    nodes <- switch(key, product11 = 11L, product7 = 7L)
    f <- multinomial_logistic_normal(5L, sigma = 0, rank = 3L, refcat = "c",
      sparse_level = level, factor_nodes = nodes, ncv_block_size = 21L)
    form <- multinomial_logistic_normal_formula(y ~ 1, f)
    form[[1L]] <- y ~ s(x, k = 4)
    form[[3L]] <- ~ z
    elapsed <- system.time({
      fit <- gam(form, family = f, data = d, method = method, optimizer = solver,
                 nei = if (cv) nei)
    })[["elapsed"]]
    if (key == "product11") ref <<- fit
    stopifnot(fit$outer.info$conv == "full convergence", fit$method == method,
              identical(fit$family$loading.map, ref$family$loading.map))
    fine <- ref$family
    check <- fine$ll(d$y, NULL, NULL, NULL, fine, eta = fitted(fit))$l0
    mass <- multinomial_logistic_normal_log_mass(fit, d$y)
    stopifnot(abs(sum(mass) - fit$l) < 1e-8)
    held <- loss <- NA_real_
    if (cv) {
      at <- attr(fit$NCV, "eta.cv")
      held <- max(abs(at - attr(ref$NCV, "eta.cv")))
      # Score whole compositions under the reference rule, even for
      # QNCV, whose own selection criterion uses a Taylor expansion.
      loss <- -fine$ll(d$y[nei$d, ], NULL, NULL, NULL, fine, eta = at)$l
    }
    V <- covariance(ref)
    data.frame(method = label, rule = key, seconds = elapsed,
      iterations = fit$outer.info$iter, sp = unname(fit$sp),
      relative_sp = unname(fit$sp / ref$sp - 1),
      criterion = as.numeric(fit$gcv.ubre),
      delta_criterion = as.numeric(fit$gcv.ubre - ref$gcv.ubre),
      max_abs_logmass = max(abs(mass - check)),
      max_coef = max(abs(coef(fit) - coef(ref))),
      relative_cov = norm(covariance(fit) - V, "F") / norm(V, "F"),
      held_out_change = held, held_out_loss11 = loss)
  }
  do.call(rbind, lapply(c("product11", "product7", "nested4", "nested5"), run))
}
fits <- do.call(rbind, lapply(c("REML", "efs", "NCV", "QNCV"), study))
print(fits, digits = 5)
write.csv(fits, file.path(args[1L], "fits.csv"), row.names = FALSE)
