# Gauss-Hermite for a standard normal expectation. The probabilists'
# Hermite recurrence gives sqrt(i) on the Jacobi matrix off-diagonal.
.logistic_normal_hermite <- function(n) {
  jacobi <- matrix(0, n, n)
  i <- seq_len(n - 1L)
  jacobi[cbind(i, i + 1L)] <- jacobi[cbind(i + 1L, i)] <- sqrt(i)
  eig <- eigen(jacobi, symmetric = TRUE)
  nodes <- eig$values
  weights <- eig$vectors[1L, ]^2
  # Restore symmetry after eigendecomposition. Some extreme nodes have
  # numerically zero weights on platforms using a relatively robust solver.
  nodes <- (nodes - rev(nodes)) / 2
  weights <- (weights + rev(weights)) / 2
  keep <- weights > 0
  list(nodes = nodes[keep], weights = weights[keep] / sum(weights))
}

.logistic_normal_halton <- function(dim) {
  n <- 4096L
  # The first dim primes give distinct bases for the radical inverses.
  bases <- integer(dim)
  bases[1L] <- 2L
  count <- 1L
  candidate <- 3L
  while (count < dim) {
    primes <- bases[seq_len(count)]
    if (all(candidate %% primes[primes <= sqrt(candidate)] != 0L)) {
      count <- count + 1L
      bases[count] <- candidate
    }
    candidate <- candidate + 2L
  }

  nodes <- matrix(0, 2L * n, dim)
  first <- seq_len(n)
  for (j in seq_len(dim)) {
    b <- bases[j]
    index <- first + 31L
    probability <- numeric(n)
    digit_weight <- 1 / b
    while (any(index > 0L)) {
      probability <- probability + (index %% b) * digit_weight
      index <- index %/% b
      digit_weight <- digit_weight / b
    }
    shift <- (j * sqrt(2)) %% 1
    probability <- (probability + shift) %% 1
    epsilon <- .Machine$double.eps / 2
    nodes[first, j] <- stats::qnorm(pmin(pmax(probability, epsilon), 1 - epsilon))
    nodes[n + first, j] <- -nodes[first, j]
  }
  list(nodes = nodes, weights = rep.int(1 / (2L * n), 2L * n))
}

.logistic_normal_rule <- local({
  rules <- new.env(parent = emptyenv())
  function(dim) {
    if (dim == 0L) return(list(nodes = matrix(numeric(), 1L, 0L), weights = 1))
    if (dim > 3L) return(.logistic_normal_halton(dim))
    key <- as.character(dim)
    rule <- rules[[key]]
    if (is.null(rule)) {
      axis <- .logistic_normal_hermite(if (dim < 3L) 64L else 20L)
      index <- do.call(expand.grid, c(rep(list(seq_along(axis$nodes)), dim),
        list(KEEP.OUT.ATTRS = FALSE)))
      nodes <- matrix(axis$nodes[unlist(index, use.names = FALSE)], nrow(index), dim)
      weights <- Reduce(`*`, lapply(index, function(i) axis$weights[i]))
      rule <- list(nodes = nodes, weights = weights / sum(weights))
      rules[[key]] <- rule
    }
    rule
  }
})

# With a large log-ratio SD, a fixed Gaussian rule can miss the transition
# between proportions close to zero and one. Integrate the smaller component
# about this transition. The two components have the same variance.
.logistic_normal_wide_moments <- function(location, sd, ref) {
  boundary <- min(8, abs(location) / sd)
  probability <- function(z) stats::plogis(sd * z - abs(location))
  expectation <- function(f) {
    integrand <- function(z) f(z) * stats::dnorm(z)
    left <- stats::integrate(integrand, -Inf, boundary, rel.tol = 1e-10,
      abs.tol = 1e-12)$value
    right <- stats::integrate(integrand, boundary, Inf, rel.tol = 1e-10,
      abs.tol = 1e-12)$value
    left + right
  }
  small <- expectation(probability)
  variance <- expectation(function(z) (probability(z) - small)^2)
  mean <- numeric(2L)
  mean[ref] <- if (location > 0) small else 1 - small
  mean[-ref] <- if (location > 0) 1 - small else small
  list(mean = mean, variance = rep.int(variance, 2L))
}

.logistic_normal_moments <- function(location, factors, ref, component_names = NULL) {
  n <- nrow(location)
  m <- ncol(location)
  mean <- variance <- matrix(0, n, m + 1L, dimnames = list(NULL, component_names))
  if (m == 0L) {
    mean[] <- 1
    return(list(mean = mean, variance = variance))
  }
  rule <- .logistic_normal_rule(m)
  for (i in seq_len(n)) {
    if (m == 1L && factors[[i]][1L, 1L] > 3) {
      fit <- .logistic_normal_wide_moments(location[i, 1L], factors[[i]][1L, 1L], ref)
      mean[i, ] <- fit$mean
      variance[i, ] <- fit$variance
      next
    }
    draws <- sweep(tcrossprod(rule$nodes, factors[[i]]), 2L, location[i, ], `+`)
    p <- .logistic_normal_center(draws, ref)
    expected <- drop(crossprod(rule$weights, p))
    expected <- expected / sum(expected)
    centered <- sweep(p, 2L, expected, `-`)
    # Summing the other components preserves variation that would otherwise
    # round off when subtracting a near-unit probability from its mean.
    large <- which.max(expected)
    if (expected[large] > 0.5) {
      complement <- rowSums(p[, -large, drop = FALSE])
      centered[, large] <- complement - sum(rule$weights * complement)
    }
    mean[i, ] <- expected
    variance[i, ] <- drop(crossprod(rule$weights, centered^2))
  }
  list(mean = mean, variance = variance)
}
