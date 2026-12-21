# Hold the 30-category fitted predictors and inner quadrature fixed.
source("tools/benchmark-mln/stage8b/setup.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
z <- readRDS(args[1L])
out <- args[2L]
dir.create(out, recursive = TRUE, showWarnings = FALSE)
ix <- z$ix
rules <- list(
  product5 = mln_product_rule(3L, 5L),
  product7 = mln_product_rule(3L, 7L),
  laplace = mln_product_rule(3L, 1L),
  sparse3 = mln_sparse_rule(3L, 3L),
  sparse4 = mln_sparse_rule(3L, 4L),
  sparse5 = mln_sparse_rule(3L, 5L),
  nested3 = mln_sparse_rule(3L, 3L, nested = TRUE),
  nested4 = mln_sparse_rule(3L, 4L, nested = TRUE),
  nested5 = mln_sparse_rule(3L, 5L, nested = TRUE),
  qmc128 = mln_qmc_rule(3L, 128L, 8L),
  qmc512basic = mln_qmc_rule(3L, 512L, 2L),
  qmc512 = mln_qmc_rule(3L, 512L, 8L),
  qmc1024 = mln_qmc_rule(3L, 1024L, 8L),
  qmc2048 = mln_qmc_rule(3L, 2048L, 8L),
  reflect256 = mln_qmc_rule(3L, 256L, 8L, reflect = TRUE),
  reflect512 = mln_qmc_rule(3L, 512L, 8L, reflect = TRUE),
  reflect1024 = mln_qmc_rule(3L, 1024L, 8L, reflect = TRUE)
)
# A separate finite difference measures the score of the implemented
# log mass, including changes in the adaptive transform. Choose one mean,
# the common log SD, and one loading on each latent axis per selected row.
j <- z$f$K + z$f$n.sd
cols <- c(1L, j, j + match(1:3, z$f$loading.map[, 2L]))
y <- z$y[ix, , drop = FALSE]
eta <- z$eta[ix, , drop = FALSE]
fd_score <- function(evaluate, step = 1e-4) {
  vapply(cols, function(k) {
    value <- function(h) {
      at <- eta
      at[, k] <- at[, k] + h
      evaluate(y, at, NULL, z$f, 0L)$l0
    }
    (value(step) - value(-step)) / (2 * step)
  }, numeric(length(ix)))
}

compare <- function(key) {
  message("Comparing ", key)
  rule <- rules[[key]]
  evaluate <- mln_integrator(rule)
  sec <- system.time(value <- evaluate(z$y, z$eta, NULL, z$f, 0L))[["elapsed"]]
  delta <- value$l0 - z$mass
  terms <- c("l1", "l2", "l3")
  result <- data.frame(rule = key, points = nrow(rule$nodes),
                       degree = if (is.null(rule$degree)) NA_integer_ else rule$degree,
                       seconds_value = sec, max_cancellation = max(value$cancellation),
                       delta_loglik = sum(delta), max_logmass = max(abs(delta)),
                       seconds_deriv = NA_real_, l1 = NA_real_, l2 = NA_real_, l3 = NA_real_,
                       fd_vs_reference = NA_real_, fd_vs_score = NA_real_)
  if (key != "laplace") {
    result$seconds_deriv <- system.time(d <- evaluate(y, eta, NULL, z$f, 3L))[["elapsed"]]
    stopifnot(max(abs(d$l0 - value$l0[ix])) < 1e-8)
    for (name in terms)
      result[[name]] <- max(abs(d[[name]] - z$derivatives[[name]]))
  }
  # Reversing an axis leaves B B' unchanged. Undo the same sign on its
  # derivatives when comparing scores in the original coordinates.
  sign <- rep(1, ncol(eta))
  sign[j + which(z$f$loading.map[, 2L] == 1L)] <- -1
  flipped <- evaluate(y, sweep(eta, 2L, sign, "*"), NULL, z$f, as.integer(key != "laplace"))
  result$sign_logmass <- max(abs(flipped$l0 - value$l0[ix]))
  result$sign_score <- if (key == "laplace") NA_real_ else
    max(abs(sweep(flipped$l1, 2L, sign, "*") - d$l1))
  fd <- fd_score(evaluate)
  result$fd_vs_reference <- max(abs(fd - z$derivatives$l1[, cols]))
  if (key != "laplace")
    result$fd_vs_score <- max(abs(fd - d$l1[, cols]))
  stopifnot(all(is.finite(delta)), all(is.finite(fd)), all(is.finite(value$cancellation)),
            key == "laplace" || all(is.finite(unlist(result[terms]))))
  print(result)
  result
}
values <- do.call(rbind, lapply(names(rules), compare))
write.csv(values, file.path(out, "accuracy.csv"), row.names = FALSE)
