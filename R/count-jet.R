# Inverting the mean is the expensive step in the CMP and hyper-Poisson
# expansions. Solve each distinct parameter pair once, keeping the original
# row order and distinguishing even very close floating-point values.
.count_moments <- function(mu, dispersion, control, invert) {
  solve_mean <- function(i) invert(mu[i], dispersion[i], control)
  if (!anyDuplicated(mu) || !anyDuplicated(dispersion)) {
    return(lapply(seq_along(mu), solve_mean))
  }

  # For constant dispersion the means alone identify the solutions.
  # Otherwise pair integer row indices so no doubles need formatting.
  key <- if (length(unique(dispersion)) == 1L) {
    mu
  } else {
    paste(match(mu, mu), match(dispersion, dispersion))
  }
  first <- which(!duplicated(key))
  z <- lapply(first, solve_mean)
  z[match(key, key[first])]
}

# CMP and hyper-Poisson invert the mean using bivariate Taylor polynomials.
# Columns are ordered by total degree, then by the power of dispersion.
.count_jet_col <- function(p, q) {
  degree <- p + q
  degree * (degree + 1) / 2 + q + 1L
}

# Precompute the indices once. The normaliser needs one more degree than
# the likelihood, whose highest derivative is fourth order.
.count_jet_specs <- lapply(1:5, function(order) {
  index <- do.call(rbind, lapply(0:order, function(d) cbind(d:0, 0:d)))
  p <- index[, 1L]
  q <- index[, 2L]
  degree <- p + q
  pairs <- lapply(seq_along(p), function(k) {
    # Both factors have zero constant term.
    i <- which(p <= p[k] & q <= q[k] & degree > 0 & degree < degree[k])
    list(i = i, j = .count_jet_col(p[k] - p[i], q[k] - q[i]))
  })
  # Multiplication by a power of the log-dispersion increment shifts
  # only the second exponent.
  shifts <- lapply(seq_along(p), function(k) {
    i <- which(degree >= p[k] & degree <= order - q[k])
    list(from = i, to = .count_jet_col(p[i], q[i] + q[k]))
  })
  list(
    p = p, q = q, degree = degree, divisors = factorial(p) * factorial(q),
    pairs = pairs, shifts = shifts
  )
})

# Truncated product of two increments, one row per observation.
.count_jet_mul <- function(x, y, spec) {
  n <- nrow(x)
  out <- matrix(0, n, length(spec$p))
  for (k in which(spec$degree >= 2L)) {
    pair <- spec$pairs[[k]]
    terms <- x[, pair$i, drop = FALSE] * y[, pair$j, drop = FALSE]
    out[, k] <- .rowSums(terms, n, length(pair$i))
  }
  out
}

.count_jet_powers <- function(x, order) {
  powers <- list(x)
  if (order > 1L) {
    spec <- .count_jet_specs[[order]]
    for (i in 2:order) {
      powers[[i]] <- .count_jet_mul(powers[[i - 1L]], x, spec)
    }
  }
  powers
}
