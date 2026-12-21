# Development checks for the experimental rules and fit adapter.
source("tools/benchmark-mln/stage8b/setup.R")

# Check every mixed monomial up to a specified degree for the small rules.
moments <- function(rule, degree) {
  x <- rule$nodes
  w <- rule$weights
  stopifnot(nrow(x) == length(w), all(w != 0), !anyDuplicated(x))
  target <- numeric(degree + 1L)
  target[1L] <- 1
  for (j in seq_len(degree %/% 2L) * 2L)
    target[j + 1L] <- (j - 1L) * target[j - 1L]
  visit <- function(j, budget, terms, expected) {
    if (j > ncol(x)) {
      stopifnot(abs(sum(terms) - expected) < 1e-10 * max(1, abs(expected)))
    } else for (k in 0:budget) {
      visit(j + 1L, budget - k, terms * x[, j]^k, expected * target[k + 1L])
    }
  }
  visit(1L, degree, w, 1)
}

set.seed(913)
seed <- .Random.seed
for (r in 3:5) {
  for (level in 0:4) {
    moments(mln_sparse_rule(r, level), 2L * level + 1L)
    moments(mln_sparse_rule(r, level, nested = TRUE), 2L * level + 1L)
  }
  for (n in c(128L, 512L, 2048L, 8192L)) for (reflect in c(FALSE, TRUE)) {
    rule <- mln_qmc_rule(r, n, 8L, reflect)
    stopifnot(identical(rule, mln_qmc_rule(r, n, 8L, reflect)),
              nrow(rule$nodes) == n, all(rule$weights > 0),
              rule$degree %in% c(2L, 4L, 6L, 8L))
    if (r == 3L) moments(rule, rule$degree + 1L)
    # Oblique projections also check mixed moments at higher ranks.
    dirs <- cbind(diag(r), seq_len(r), (-1)^seq_len(r), sin(seq_len(r)))
    projected <- rule$nodes %*% sweep(dirs, 2L, sqrt(colSums(dirs^2)), "/")
    for (j in seq_len(rule$degree + 1L)) {
      target <- c(0, 1, 0, 3, 0, 15, 0, 105, 0)[j]
      stopifnot(max(abs(colSums(projected^j * rule$weights) - target)) < 1e-10)
    }
  }
}
moments(mln_sparse_rule(1L, 2L, nested = TRUE), 15L)
stopifnot(identical(seed, .Random.seed),
          inherits(try(mln_qmc_rule(3L, 127L), silent = TRUE), "try-error"))
for (neg in c(1 - 1e-12, 1, 2)) {
  failed <- try(mln_signed_normalise(log(c(1, neg)), 1L, c(1, -1)), silent = TRUE)
  stopifnot(inherits(failed, "try-error"))
}
signed <- mln_signed_normalise(1000 + log(c(7, 3)), 1L, c(1, -1))
stopifnot(abs(signed$logmass - 1000 - log(4)) < 1e-12,
          max(abs(signed$prob - c(7, -3) / 4)) < 1e-12)

# Agreement with the installed family for mixed and pure factors, a
# non-default reference, distinct row loadings, case weights and zeroes.
deriv <- getFromNamespace(".mln_deriv", "inlaws")
y <- rbind(c(3, 2, 0, 6, 4, 0), c(0, 3, 6, 2, 1, 4), c(1, 0, 1, 5, 2, 7))
wt <- c(0.6, 1.4, 0)
for (sd in list(NULL, 0)) {
  f <- multinomial_logistic_normal(5L, rank = 3L, refcat = 2L, sigma = sd,
    anchors = c(4, 5, 1), nodes = 9L, factor_nodes = 5L)
  p <- f$nlp
  eta <- matrix(0.32 * sin(seq_len(3L * p)), 3L)
  if (f$n.sd) eta[, 6L] <- log(c(0.3, 0.4, 0.5))
  metric <- matrix(cos(seq_len(3L * choose(p + 1L, 2L))), 3L)
  ref <- deriv(y, eta, wt, f, 3L)
  rules <- list(product = mln_product_rule(3L, 5L), sparse = mln_sparse_rule(3L, 4L),
    nested = mln_sparse_rule(3L, 4L, TRUE), qmc = mln_qmc_rule(3L, 512L),
    reflect = mln_qmc_rule(3L, 256L, 8L, TRUE))
  for (name in names(rules)) {
    evaluate <- mln_integrator(rules[[name]])
    ans <- evaluate(y, eta, wt, f, 3L)
    stopifnot(identical(ans, evaluate(y, eta, wt, f, 3L)))
    if (name == "product") for (key in c("l", "l0", "l1", "l2", "l3"))
      stopifnot(max(abs(ans[[key]] - ref[[key]])) < 1e-10)
    if (name != "qmc") for (k in 1:3) {
      flip <- rep(1, p)
      flip[5L + f$n.sd + which(f$loading.map[, 2L] == k)] <- -1
      rev <- evaluate(y, sweep(eta, 2L, flip, "*"), wt, f, 1L)
      stopifnot(max(abs(ans$l0 - rev$l0)) < 1e-10,
                max(abs(ans$l1 - sweep(rev$l1, 2L, flip, "*"))) < 1e-10)
    }
    direct <- evaluate(y, eta, wt, f, 3L, metric = metric)
    for (i in seq_len(nrow(y))) {
      third <- matrix(ans$l3[i, f$tri$i3], p)
      expected <- third %*% metric[i, f$tri$i2]
      stopifnot(max(abs(direct$contracted[i, ] - expected)) < 1e-9)
    }
  }
  single <- mln_integrator(mln_product_rule(3L, 1L))
  stopifnot(inherits(try(single(y, eta, wt, f, 1L), silent = TRUE), "try-error"))
  # At zero loadings all rules must recover the rank-zero joint mass.
  q <- f$K + f$n.sd
  eta[, (q + 1L):p] <- 0
  base <- multinomial_logistic_normal(5L, refcat = 2L, sigma = sd, nodes = 9L)
  truth <- deriv(y, eta[, seq_len(q)], wt, base, 0L)$l0
  for (evaluate in c(lapply(rules, mln_integrator), list(single)))
    stopifnot(max(abs(evaluate(y, eta, wt, f, 0L)$l0 - truth)) < 1e-10)
}
message("Stage 8b integration checks passed")
