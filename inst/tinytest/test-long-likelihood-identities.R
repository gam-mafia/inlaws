source("helpers.R", local = TRUE)

# Enumerate each whole composition once, including all possible zero cells.
# Generate the reference mass by splitting off one category at a time with
# conditional binomial or beta-binomial probabilities.
log_mass <- function(y, p, phi) {
  left <- rowSums(y)
  lp <- numeric(nrow(y))
  for (j in seq_len(ncol(y) - 1L)) {
    a <- p[, j]
    b <- rowSums(p[, (j + 1L):ncol(y), drop = FALSE])
    k <- y[, j]
    lp <- lp + if (is.null(phi)) {
      dbinom(k, left, a / (a + b), log = TRUE)
    } else {
      lchoose(left, k) + lbeta(k + phi * a, left - k + phi * b) -
        lbeta(phi * a, phi * b)
    }
    left <- left - k
  }
  lp
}

check_support <- function(J, N, phi, skew, slopes = FALSE) {
  label <- sprintf("J=%d, N=%d, phi=%g, skew=%s, slopes=%s", J, N, phi, skew, slopes)
  grid <- as.matrix(expand.grid(rep(list(0:N), J - 1L)))
  y <- grid[rowSums(grid) <= N, , drop = FALSE]
  y <- cbind(y, N - rowSums(y))

  # Each covariate setting needs the entire support. Use different
  # covariates for category two's log odds and the log concentration.
  x <- if (slopes) rep(c(-1, 0, 1), each = nrow(y)) else rep(0, nrow(y))
  if (slopes) y <- rbind(y, y, y)
  z <- x^2
  id <- rep(seq_len(nrow(y)), each = J)
  taxon <- rep(seq_len(J), nrow(y))
  odds <- if (skew) seq_len(J)^2 else rep(1, J)
  p <- matrix(odds, nrow(y), J, byrow = TRUE)
  p[, 2L] <- p[, 2L] * exp(0.7 * x)
  p <- p / rowSums(p)
  dm <- is.finite(phi)
  lp <- log_mass(y, p, if (dm) phi * exp(-0.4 * z) else NULL)
  pr <- exp(lp)

  X <- diag(J)[taxon, -1L, drop = FALSE]
  beta <- log(odds[-1L] / odds[1L])
  if (slopes) {
    X <- cbind(X, x[id] * (taxon == 2L))
    beta <- c(beta, 0.7)
  }
  if (dm) {
    k <- ncol(X)
    X <- cbind(X, 1)
    beta <- c(beta, log(phi))
    if (slopes) {
      X <- cbind(X, z[id])
      beta <- c(beta, -0.4)
    }
    attr(X, "lpi") <- list(seq_len(k), (k + 1L):ncol(X))
  }
  fam <- if (dm) dirmult_long(id, taxon) else multinomial_long(id, taxon)
  count <- c(t(y))
  fit <- fam$ll(count, X, beta, rep(1, length(count)), fam, deriv = 1L, ncv = TRUE)
  expect_max_error(fit$l0, lp, 1e-10, info = label)
  expect_max_error(rowsum(exp(fit$l0), x), rep(1, length(unique(x))), 1e-10,
                   info = label)

  # The NCV representation gives a score per composition. Taking its
  # outer product before averaging retains the off-diagonal information.
  scores <- if (dm) {
    Reduce(`+`, lapply(seq_along(fit$design), function(j)
      fit$design[[j]] * fit$l1[, j]))
  } else {
    rowsum(fit$Z * fit$score, id)
  }
  # Weight the ordinary likelihood derivatives by independently computed
  # probabilities. Both score paths should average to zero, and the expected
  # negative Hessian should equal the second moment of the score.
  avg <- fam$ll(count, X, beta, pr[id], fam, deriv = 1L)
  expected <- rowsum(pr * scores, x)
  expect_max_error(expected, numeric(length(expected)), 1e-10, info = label)
  expect_max_error(avg$lb, numeric(length(beta)), 1e-10, info = label)
  expect_scaled_equal(-avg$lbb, crossprod(scores, pr * scores), 1e-10, info = label)
}

# Inf denotes ordinary multinomial sampling. A total of one carries no
# information on concentration, even at very different finite precisions.
for (phi in c(Inf, 0.25, 12, 100)) {
  for (J in 2:4) {
    for (N in c(1L, 2L, 5L, 12L)) {
      for (skew in c(FALSE, TRUE)) check_support(J, N, phi, skew)
    }
  }
  check_support(3L, 5L, phi, skew = TRUE, slopes = TRUE)
}
