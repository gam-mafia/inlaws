# Full estimation with independent variation as well as shared factors.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
profile <- length(args) == 2L && args[2L] == "profile"
stopifnot(length(args) == 1L || profile)
study <- function(r) {
  set.seed(2625L + r)
  n <- 54L
  J <- r + 4L
  d <- data.frame(x = sample(seq(0, 1, length.out = n)))
  sd <- 0.26
  B <- qr.Q(qr(matrix(rnorm(J * r), J))) * 0.85
  logits <- tcrossprod(matrix(rnorm(n * r), n), B) + matrix(rnorm(n * J, sd = sd), n)
  logits[, 2L] <- logits[, 2L] + sin(6 * d$x)
  totals <- sample(180:350, n)
  d$y <- t(vapply(seq_len(n), function(i)
    drop(rmultinom(1L, totals[i], exp(logits[i, ]))), integer(J)))
  f <- multinomial_logistic_normal(J - 1L, rank = r, sparse_level = 5L)
  if (profile) {
    # Time both post-processing calls in a separate repeat of the fit.
    timing <- new.env(parent = emptyenv())
    timed <- function(fn, key) {
      force(fn)
      force(key)
      function(...) {
        before <- proc.time()[["elapsed"]]
        ans <- fn(...)
        timing[[key]] <- proc.time()[["elapsed"]] - before
        ans
      }
    }
    f$null.deviance <- timed(f$null.deviance, "null")
    f$check.integration <- timed(f$check.integration, "accuracy")
  }
  formulas <- multinomial_logistic_normal_formula(y ~ 1, f)
  formulas[[1L]] <- y ~ s(x, k = 4)
  elapsed <- system.time({
    g <- gam(formulas, family = f, data = d, method = "REML", optimizer = "efs",
             control = gam.control(trace = TRUE, nthreads = 2L))
  })[["elapsed"]]
  print(g$outer.info$conv)
  est <- exp(fitted(g)[1L, J])
  if (profile) {
    stopifnot(is.finite(timing$null), is.finite(timing$accuracy))
    return(data.frame(rank = r, total = elapsed,
      fit = elapsed - timing$null - timing$accuracy,
      null = timing$null, accuracy = timing$accuracy,
      sp = unname(g$sp), estimate = est, convergence = g$outer.info$conv))
  }
  mass <- multinomial_logistic_normal_log_mass(g, d$y)
  product <- g
  product$family$sparse.grid <- product$family$sparse_level <- NULL
  product$family$factor_nodes <- 9L
  fine <- multinomial_logistic_normal_log_mass(product, d$y)
  stopifnot(is.finite(est), all(is.finite(fine)))
  data.frame(rank = r, level = 5L, n, J, seconds = elapsed, truth = sd, estimate = est,
    sp = unname(g$sp), iterations = g$outer.info$iter, convergence = g$outer.info$conv,
    max_logmass = max(abs(fine - mass)))
}
results <- list()
ranks <- if (profile) 4L else 4:5
filename <- if (profile) "profile.csv" else "dispersion.csv"
for (r in ranks) {
  results[[length(results) + 1L]] <- study(r)
  write.csv(do.call(rbind, results), file.path(args[1L], filename), row.names = FALSE)
}
