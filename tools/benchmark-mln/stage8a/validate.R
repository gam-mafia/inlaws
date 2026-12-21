# Check the fitted likelihood, loadings and recovery. Vary only the
# factor grid for the derivative comparison at fixed fitted coefficients.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
z <- readRDS(args[1L])
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
g <- z$fit
truth <- z$sim
eta <- as.matrix(g$linear.predictors)
y <- g$y
f <- g$family
stopifnot(nrow(y) == 105L, ncol(y) == 30L, length(g$sp) == 29L,
          f$rank == 3L, f$n.sd == 1L, f$factor_nodes == 7L,
          g$outer.info$conv == "full convergence")
B <- multinomial_logistic_normal_loadings(g, rotation = "procrustes", target = truth$B)
s <- multinomial_logistic_normal_scores(g, rotation = "procrustes", target = truth$B)
u <- diag(cor(s$mean, truth$U))
C <- diag(nrow(B)) - 1 / nrow(B)
V <- function(A, sd) C %*% (tcrossprod(A) + diag(sd^2, nrow(A))) %*% C
sigma <- exp(eta[1L, 30L])
reference <- V(truth$B, truth$sigma)
recovery <- data.frame(J = ncol(y), n = nrow(y), zero_fraction = mean(y == 0),
  rank = f$rank, coefficients = length(coef(g)), smooths = length(g$sp),
  iterations = g$outer.info$iter, logLik = g$l, sd_true = truth$sigma, sd = sigma,
  loading_cor = cor(c(C %*% B), c(C %*% truth$B)),
  score1 = u[1L], score2 = u[2L], score3 = u[3L],
  relative_cov_error = norm(V(B, sigma) - reference, "F") / norm(reference, "F"))
print(recovery)
write.csv(recovery, file.path(out, "recovery.csv"), row.names = FALSE)

# Check all rows with the fitted rule, then repeat at the higher order
# from the family sensitivity check. Keep outer nodes fixed here.
evaluate <- getFromNamespace(".mln_deriv", "inlaws")
f$nthreads <- 2L
initial <- evaluate(y, eta, NULL, f, 0L)$l0
stopifnot(abs(sum(initial) - g$l) < 1e-7)
fine <- f
fine$factor_nodes <- 11L
check <- evaluate(y, eta, NULL, fine, 0L)$l0
rows <- data.frame(row = seq_len(nrow(y)), total = rowSums(y), zeros = rowSums(y == 0),
                   logmass7 = initial, logmass11 = check, abs_diff = abs(initial - check))
stopifnot(all(is.finite(rows$abs_diff)))
print(summary(rows$abs_diff))
write.csv(rows, file.path(out, "row-masses.csv"), row.names = FALSE)

# Inspect the smallest and largest count totals and the sample most
# sensitive to node order. Use the same rows at all integration orders.
ix <- unique(c(which.min(rows$total), which.max(rows$total), which.max(rows$abs_diff)))
values <- function(m) {
  rule <- f
  rule$factor_nodes <- m
  evaluate(y[ix, , drop = FALSE], eta[ix, , drop = FALSE], NULL, rule, 3L)
}
ref <- values(15L)
compare <- function(m) {
  test <- values(m)
  parts <- c("l0", "l1", "l2", "l3")
  do.call(rbind, lapply(parts, function(key) {
    err <- abs(test[[key]] - ref[[key]])
    data.frame(nodes = m, reference = 15L, component = key,
               rows = paste(ix, collapse = " "), max_abs = max(err),
               max_scaled = max(err / (1 + abs(ref[[key]]))))
  }))
}
accuracy <- do.call(rbind, lapply(c(5L, 7L, 9L, 11L, 13L), compare))
stopifnot(all(is.finite(accuracy$max_abs)))
print(accuracy, row.names = FALSE)
write.csv(accuracy, file.path(out, "sensitivity.csv"), row.names = FALSE)
