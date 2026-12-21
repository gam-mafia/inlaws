args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
a <- readRDS(args[1L])
b <- readRDS(args[2L])
stopifnot(length(a) == 12L, length(b) == length(a))
compare <- function(i) {
  x <- a[[i]]
  y <- b[[i]]
  r <- 4L + (i %% 2L)
  # These cases have K = rank. The free loadings are the final
  # intercepts, one lower triangular column at a time.
  column <- rep(seq_len(r), r:1L)
  start <- length(x$coefficients) - length(column)
  aligned <- y$coefficients
  for (j in seq_len(r)) {
    pos <- start + which(column == j)
    if (sum(aligned[pos] * x$coefficients[pos]) < 0)
      aligned[pos] <- -aligned[pos]
  }
  data.frame(case = i, rank = r, lower_totals = i > 6L,
             before = x$deviance, after = y$deviance, change = y$deviance - x$deviance,
             log_sp_change = log(y$sp / x$sp),
             relative_cov = norm(y$covariance - x$covariance, "F") / norm(x$covariance, "F"),
             max_coef = max(abs(y$coefficients - x$coefficients)),
             max_aligned = max(abs(aligned - x$coefficients)),
             old_conv = x$convergence, new_conv = y$convergence,
             old_warnings = length(x$warnings), new_warnings = length(y$warnings))
}
tab <- do.call(rbind, lapply(seq_along(a), compare))
print(tab, digits = 4)
write.csv(tab, args[3L], row.names = FALSE)
stopifnot(max(tab$relative_cov) < 1e-5, max(abs(tab$change)) < 1e-5,
          max(abs(tab$log_sp_change)) < 1e-5, max(tab$max_aligned) < 1e-5,
          all(tab$old_conv == "full convergence"),
          all(tab$new_conv == "full convergence"))
