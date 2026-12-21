suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
env <- new.env(parent = asNamespace("inlaws"))
# Instrument a private copy and leave the installed namespace unchanged.
env$.mln_null <- getFromNamespace(".mln_null", "inlaws")
environment(env$.mln_null) <- env
if (exists(".mln_null_refine", envir = parent.env(env), inherits = FALSE)) {
  original <- getFromNamespace(".mln_null_refine", "inlaws")
  env$.mln_null_refine <- function(...) {
    z <- original(...)
    if (!is.null(z)) ok <<- TRUE
    z
  }
}
test <- function(i) {
  set.seed(31000L + i)
  r <- ((i - 1L) %% 3L) + 1L
  J <- r + 4L
  n <- 38L
  mode <- ((i - 1L) %/% 3L) %% 6L
  sigma <- if (mode < 3L) 0 else if (mode == 3L) 0.4 else NULL
  f <- multinomial_logistic_normal(J - 1L, rank = r, sigma = sigma, refcat = 2L,
     nodes = 9L, factor_nodes = if (r == 1) 11L else 7L)
  B <- matrix(rnorm(J * r, sd = c(0.1, 0.45, 0.95, 0.45, 0.25, 0.5)[mode + 1L]), J)
  if ((i %/% 18L) %% 2L) B[, 1L] <- 0.01 * B[, 1L]
  x <- rnorm(n)
  mu <- rep_len(seq(-1, 1, length.out = J), J)
  scores <- matrix(rnorm(n * r), n)
  logit <- sweep(tcrossprod(scores, B), 2L, mu, "+") +
    matrix(rnorm(n * J, sd = if (is.null(sigma)) 0.35 else sigma), n)
  o <- x * 0.2
  logit[, 1L] <- logit[, 1L] + o
  totals <- if (mode == 0L) sample(2:14, n, TRUE) else sample(10:140, n, TRUE)
  y <- t(vapply(seq_len(n), function(k) {
    drop(rmultinom(1L, totals[k], exp(logit[k, ])))
  }, integer(J)))
  wt <- sample(c(0, 0.5, 1, 1, 2), n, TRUE)
  if (any(colSums(wt * y) == 0)) return(NULL)
  ok <<- FALSE
  seconds <- system.time(value <- env$.mln_null(y, wt, list(o), f))[["elapsed"]]
  stopifnot(is.finite(value))
  data.frame(i, rank = r, mode, refined = ok, seconds, value)
}
z <- do.call(rbind, lapply(seq_len(54L), test))
print(table(z$rank, z$refined))
write.csv(z, file.path(args[1L], paste0("stress-", args[2L], ".csv")), row.names = FALSE)
