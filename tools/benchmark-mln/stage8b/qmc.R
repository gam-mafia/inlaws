# Fixed Sobol points for a standard Gaussian expectation. Generate once
# outside the objective. Only the posterior change of variables varies
# between observations or optimizer steps. The qrng dependency is confined
# to this benchmark. No scrambling or changes to the R RNG state.
mln_qmc_rule <- function(rank, n, degree = 6L, reflect = FALSE) {
  positive_integer <- function(x) {
    is.numeric(x) && length(x) == 1L && is.finite(x) &&
      x >= 1 && x <= .Machine$integer.max && x == floor(x)
  }
  stopifnot(positive_integer(rank), positive_integer(n),
            n >= 2 * rank, log2(n) == floor(log2(n)),
            positive_integer(degree), degree %in% c(2L, 4L, 6L, 8L),
            is.logical(reflect), length(reflect) == 1L, !is.na(reflect))
  copies <- if (reflect) 2^rank else 2L
  stopifnot(n >= copies)
  m <- as.integer(n / copies)
  # Shift each dyadic cell to its midpoint. Draw in one half-space for
  # antithetic pairs or in the positive orthant for all sign reflections.
  # A wider N(0, 2I) proposal improves coverage of the tails. Its
  # normalizing constant cancels below.
  u <- matrix(qrng::sobol(m, d = rank, randomize = "none"), m, rank)
  u <- u + 0.5 / m
  if (reflect) u <- (1 + u) / 2 else u[, 1L] <- u[, 1L] / 2
  z <- sqrt(2) * stats::qnorm(u)
  w <- exp(-rowSums(z^2) / 4)
  w <- w / sum(w)
  if (reflect) {
    # All cross-moments between distinct coordinates vanish by symmetry.
    z <- sweep(z, 2L, sqrt(colSums(z^2 * w)), "/")
  } else {
    z <- z %*% backsolve(chol(crossprod(z, z * w)), diag(rank))
  }

  # Odd total degrees integrate to zero by reflection. For even orders
  # above two, adjust weights by the smallest relative change (in L2)
  # giving the exact Gaussian moments. Keep only positive rules. Limit
  # the size of the moment system for the higher-rank experiments.
  actual <- 2L
  while (degree > 2L) {
    powers <- seq.int(2L, degree, 2L)
    if (reflect) powers <- powers %/% 2L
    size <- 1 + sum(choose(rank + powers - 1L, powers))
    if (size < m && size <= 512L && m * size <= 2^23) {
      candidate <- mln_qmc_weights(z, w, powers, reflect)
      if (!is.null(candidate)) {
        w <- candidate
        actual <- as.integer(degree)
        break
      }
    }
    degree <- degree - 2L
  }
  if (reflect) {
    signs <- as.matrix(expand.grid(rep(list(c(1, -1)), rank),
                                   KEEP.OUT.ATTRS = FALSE))
    nodes <- z[rep(seq_len(m), copies), , drop = FALSE] *
      unname(signs[rep(seq_len(copies), each = m), , drop = FALSE])
  } else {
    nodes <- rbind(z, -z)
  }
  list(nodes = nodes, weights = rep(w / copies, copies), degree = actual)
}

mln_qmc_weights <- function(z, w, powers, reflect = FALSE) {
  rank <- ncol(z)
  p <- matrix(1, nrow(z), 1L)
  moment <- 1
  # With all sign reflections, only products of squared coordinates
  # can have nonzero expectations.
  if (reflect) z <- z^2
  for (k in powers) {
    # All unordered products of k columns, allowing repeated indices.
    index <- utils::combn(rank + k - 1L, k) - (seq_len(k) - 1L)
    term <- z[, index[1L, ], drop = FALSE]
    if (k > 1L) for (j in 2:k) term <- term * z[, index[j, ], drop = FALSE]
    p <- cbind(p, term)
    moment <- c(moment, apply(index, 2L, function(i) {
      a <- tabulate(i, rank)
      if (reflect) a <- 2L * a
      prod(c(1, 0, 1, 0, 3, 0, 15, 0, 105)[a + 1L])
    }))
  }
  # Solve t(p * w) %*% delta = moment - t(p) %*% w by QR.
  x <- p * w
  decomp <- qr(x)
  if (decomp$rank < ncol(x)) return(NULL)
  b <- (moment - colSums(x))[decomp$pivot]
  v <- backsolve(qr.R(decomp), b, transpose = TRUE)
  delta <- qr.qy(decomp, c(v, numeric(nrow(x) - ncol(x))))
  out <- w * (1 + delta)
  if (all(is.finite(out)) && all(out > 0) &&
      max(abs(crossprod(p, out) - moment)) < 1e-10) out else NULL
}
