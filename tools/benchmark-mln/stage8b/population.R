# Population comparison at known mean and loading directions. Enumerating
# every count vector removes sampling error from this one-dimensional fit.
source("tools/benchmark-mln/stage8b/setup.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 1L)
f <- multinomial_logistic_normal(3L, sigma = 0, rank = 3L, factor_nodes = 7L)
mu <- c(0.7, -0.5, -1.5)
B <- rbind(c(0.9, 0, 0), c(-0.25, 0.75, 0), c(0.15, -0.4, 0.65))
rules <- list(product7 = mln_product_rule(3L, 7L),
              laplace = mln_product_rule(3L, 1L),
              sparse4 = mln_sparse_rule(3L, 4L),
              nested4 = mln_sparse_rule(3L, 4L, nested = TRUE),
              qmc512 = mln_qmc_rule(3L, 512L, 8L),
              reflect256 = mln_qmc_rule(3L, 256L, 8L, reflect = TRUE))

# Independent reference. Average the exact multinomial mass under the
# standard Gaussian prior with no posterior-mode transformation.
prior_mass <- function(y, N, order) {
  gh <- mln_product_rule(3L, order)
  logits <- sweep(tcrossprod(gh$nodes, B), 2L, mu, "+")
  denom <- N * log1p(rowSums(exp(logits)))
  constant <- lgamma(N + 1) - rowSums(lgamma(y + 1))
  prob <- numeric(nrow(y))
  for (first in seq.int(1L, nrow(y), by = 16L)) {
    ix <- first:min(first + 15L, nrow(y))
    kernel <- exp(tcrossprod(logits, y[ix, -1L, drop = FALSE]) - denom)
    prob[ix] <- exp(constant[ix]) * drop(crossprod(gh$weights, kernel))
  }
  stopifnot(all(prob > 0), abs(sum(prob) - 1) < 1e-10)
  prob
}

study <- function(N) {
  counts <- as.matrix(expand.grid(rep(list(0:N), 3L)))
  counts <- counts[rowSums(counts) <= N, ]
  y <- cbind(N - rowSums(counts), counts)
  stopifnot(nrow(y) == choose(N + 3L, 3L), all(rowSums(y) == N))
  truth <- prior_mass(y, N, 41L)
  sensitivity <- max(abs(truth - prior_mass(y, N, 31L)))
  compare <- function(key) {
    message("Total ", N, " ", key)
    evaluate <- mln_integrator(rules[[key]])
    value <- function(a) {
      theta <- c(mu, a * B[f$loading.map])
      eta <- matrix(theta, nrow(y), length(theta), byrow = TRUE)
      evaluate(y, eta, NULL, f, 0L)$l0
    }
    # Preserve the raw joint approximation used by a fit. Renormalising
    # over all outcomes would change the approximate objective function.
    obj <- function(a) sum(truth * value(a))
    opt <- optimize(obj, c(0.5, 1.5), maximum = TRUE, tol = 1e-7)
    at_truth <- value(1)
    stopifnot(is.finite(opt$objective), opt$maximum > 0.51, opt$maximum < 1.49)
    data.frame(total = N, outcomes = nrow(y), rule = key,
      ref_sensitivity = sensitivity, mass_sum = sum(exp(at_truth)),
      max_logmass = max(abs(at_truth - log(truth))),
      loading_scale = opt$maximum, covariance_scale = opt$maximum^2)
  }
  do.call(rbind, lapply(names(rules), compare))
}
tab <- do.call(rbind, lapply(c(3L, 8L, 15L), study))
print(tab)
write.csv(tab, file.path(args[1L], "population.csv"), row.names = FALSE)
