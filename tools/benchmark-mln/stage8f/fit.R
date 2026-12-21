# Elapsed times for one complete EFS fit. Instrument private copies only.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L || (length(args) == 3L && args[3L] == "no-pilot"))
label <- args[1L]
prefix <- args[2L]
stopifnot(label %in% c("large4", "large5", "mixed4", "mixed5"))
r <- as.integer(sub(".*([45])$", "\\1", label))
large <- startsWith(label, "large")
threads <- if (large) 4L else 2L
if (large) {
  source("tools/benchmark-mln/stage8d/community.R")
  d <- high_community(r)$data
  f <- multinomial_logistic_normal(29, sigma = 0, rank = r, sparse_level = 5L)
  form <- multinomial_logistic_normal_formula(y ~ s(x, k = 4, bs = "cr"), f)
} else {
  source("tools/benchmark-mln/stage8e/fixture.R")
  z <- mixed(r)
  f <- z$f
  d <- z$data
  form <- z$form
}
# Allow a paired control in a single stage 8i installation. The
# fixtures have already constructed their families with default starts.
if (length(args) == 3L) {
  stopifnot(isTRUE(f$efs.pilot))
  f$efs.pilot <- FALSE
}
source("tools/benchmark-mln/stage8f/timers.R")
stopifnot(identical(f$ll, ns$.mln_ll), ns$.mln_stage() == 8L)

# Record the actual predictors. Coefficients may be reparameterised
# between calls to gam.fit5. Keep these small matrices for exact replays.
rows <- predictors <- list()
solve_id <- 0L
f$ll <- function(y, X, coef, wt, family, offset = NULL, deriv = 0, ...) {
  # mgcv first calls ll from initial.spg. The collector checks that
  # all subsequent solve boundaries agree with the gam.fit5 trace.
  iter <- get0("iter", parent.frame(), inherits = FALSE, ifnotfound = 0L)
  if (iter == 0L) solve_id <<- solve_id + 1L
  stopifnot(deriv %in% 0:1, solve_id > 0L, family$nthreads == threads)
  i <- length(rows) + 1L
  predictors[[i]] <<- ns$.dirichlet_eta(X, coef, offset)
  totals[] <<- 0
  before <- clock()
  ans <- ll(y, X, coef, wt, family, offset = offset, deriv = deriv, ...)
  elapsed <- clock() - before
  rows[[i]] <<- c(solve = solve_id, iter = iter, deriv = deriv, loglik = ans$l,
                   seconds = elapsed, totals)
  if (i %% 10L == 0L || iter == 0L) {
    message("Call ", i, ", solve ", solve_id, ", iteration ", iter, ", deriv ", deriv,
            ", seconds ", round(elapsed, 3))
    write.csv(do.call(rbind, rows), paste0(prefix, "-calls.csv"), row.names = FALSE)
  }
  ans
}
post <- c(null = 0, accuracy = 0)
after <- function(fun, key) {
  force(fun)
  force(key)
  function(...) {
    t <- clock()
    ans <- fun(...)
    post[[key]] <<- clock() - t
    message(key, " ", post[[key]])
    ans
  }
}
f$null.deviance <- after(f$null.deviance, "null")
f$check.integration <- after(f$check.integration, "accuracy")
time <- system.time({
  g <- gam(form, family = f, data = d, method = "REML", optimizer = "efs",
           control = gam.control(trace = TRUE, nthreads = threads))
})
calls <- as.data.frame(do.call(rbind, rows))
write.csv(calls, paste0(prefix, "-calls.csv"), row.names = FALSE)
stopifnot(g$outer.info$conv == "full convergence", is.finite(g$null.deviance),
          all(is.finite(coef(g))), all(is.finite(g$sp)), all(post > 0),
          sum(calls$moments) > 0, sum(calls$conditional) > 0,
          if (large) sum(calls$quadrature) == 0 else sum(calls$quadrature) > 0)
result <- list(case = label, rank = r, n = nrow(d), J = ncol(d$y), threads = threads,
               nodes = nrow(f$sparse.grid$nodes), time = time, post = post, calls = calls,
               predictors = predictors, final = g$linear.predictors, par = coef(g),
               sp = g$sp, deviance = deviance(g), null_deviance = g$null.deviance,
               sd = if (large) 0 else exp(fitted(g)[1L, ncol(d$y)]),
               iterations = g$outer.info$iter, parallel = ns$.mln_parallel())
saveRDS(result, paste0(prefix, ".rds"))
print(time)
print(colSums(calls))
