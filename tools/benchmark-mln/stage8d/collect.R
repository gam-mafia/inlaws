# Rescore complete 30-category fits without changing parameter estimates.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) >= 2L)
collect <- function(path) {
  z <- readRDS(path)
  g <- z$fit
  truth <- z$truth
  y <- g$y
  test <- truth$test
  stopifnot(identical(truth$data$x, test$x), identical(colnames(test$y), colnames(y)))
  mass <- multinomial_logistic_normal_log_mass(g, y)
  held <- multinomial_logistic_normal_log_mass(g, test$y, newdata = test)
  fine <- g
  fine$family$sparse.grid <- fine$family$sparse_level <- NULL
  fine$family$factor_nodes <- 9L
  train9 <- multinomial_logistic_normal_log_mass(fine, y)
  test9 <- multinomial_logistic_normal_log_mass(fine, test$y, newdata = test)
  stopifnot(abs(sum(mass) - g$l) < 1e-6, all(is.finite(test9)))

  # Check the public prediction, simulation and residual methods on
  # fitted objects. For the simulation supply new, varying totals.
  x <- test[1:4, ]
  pr <- predict(g, newdata = x, type = "response", se.fit = TRUE)
  stopifnot(max(abs(rowSums(pr$fit) - 1)) < 1e-10, all(is.finite(pr$se.fit)))
  set.seed(515)
  draws <- grouped_response_draws(g, rbind(coef(g), coef(g)), newdata = x, totals = 101:104)
  stopifnot(all(apply(draws, c(1L, 3L), sum) == rep(101:104, 2L)))
  pit <- gratia::quantile_residuals(g, type = "pit", seed = 512)
  stopifnot(identical(dim(pit), dim(y)), all(is.finite(pit) & pit >= 0 & pit <= 1))

  # Use score posteriors for recovery on the training rows only.
  B <- multinomial_logistic_normal_loadings(g, rotation = "procrustes", target = truth$B)
  sc <- multinomial_logistic_normal_scores(g, rotation = "procrustes", target = truth$B)
  correlations <- diag(cor(sc$mean, truth$U))
  centered <- function(B) tcrossprod(sweep(B, 2L, colMeans(B), "-"))
  V <- centered(truth$B)
  err <- norm(centered(B) - V, "F") / norm(V, "F")
  log <- readLines(sub("rds$", "log", path))
  rss <- grep("maximum resident set size", log, value = TRUE)
  peak <- if (length(rss)) as.numeric(sub(" .*", "", trimws(rss))) / 2^20 else NA_real_
  data.frame(rank = g$family$rank, level = g$family$sparse_level, n = nrow(y),
    J = ncol(y), zeros = mean(y == 0), smooths = length(g$sp), coefficients = length(coef(g)),
    seconds = z$time[["elapsed"]], rss_mib = peak, iterations = g$outer.info$iter,
    convergence = g$outer.info$conv, max_train_logmass = max(abs(mass - train9)),
    max_test_logmass = max(abs(held - test9)), test_loss = -mean(test9),
    relative_cov = err, min_cor = min(correlations), max_cor = max(correlations))
}
large <- do.call(rbind, lapply(args[-1L], collect))
print(large)
write.csv(large, args[1L], row.names = FALSE)
