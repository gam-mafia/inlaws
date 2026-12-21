source("helpers.R", local = TRUE)
deriv <- getFromNamespace(".mln_deriv", "inlaws")

# Expand both symmetric arrays before contracting. In particular, off-diagonal
# entries occur twice in this dense calculation and only once in the input.
check_trace <- function(f, extreme = FALSE, wt = c(1.7, 0, 0.6, 1)) {
  p <- f$nlp
  n <- 4L
  y <- matrix(seq_len(n * (f$K + 1L)) %% 7L, n)
  colnames(y) <- paste0("y", seq_len(ncol(y)))
  eta <- matrix(0.35 * sin(seq_len(n * p)), n)
  if (f$n.sd) {
    j <- f$K + seq_len(f$n.sd)
    eta[, j] <- eta[, j] - 1
  }
  if (extreme) eta[1, ] <- c(40, 0, -30)

  # Two general symmetric metrics and the rank-one and mixed products
  # used for contractions with neighbourhood deletion directions.
  A <- matrix(cos(seq_len(n * choose(p + 1L, 2L))), n)
  u <- sin(seq_len(p))
  v <- cos(seq_len(p))
  packed <- lower.tri(diag(p), diag = TRUE)
  A[3, ] <- tcrossprod(u)[packed]
  A[4, ] <- ((tcrossprod(u, v) + tcrossprod(v, u)) / 2)[packed]

  full <- deriv(y, eta, wt, f, 3L)
  direct <- deriv(y, eta, wt, f, 3L, metric = A)
  info <- paste("rank", f$rank, "predictors", p, "SDs", f$n.sd)
  keys <- c("l", "l0", "l1", "l2")
  expect_identical(direct[keys], full[keys], info = info)
  expect_true(is.null(direct$l3), info = info)
  expect_identical(dim(direct$contracted), dim(eta), info = info)
  expected <- matrix(0, n, p)
  for (i in seq_len(n)) {
    third <- matrix(full$l3[i, f$tri$i3], p)
    expected[i, ] <- third %*% A[i, f$tri$i2]
  }
  expect_reference_equal(direct$contracted, expected, 2e-10, info = info)
  if (extreme) {
    # Here even the largest third derivative is below machine precision
    # relative to the sample total. Check the surviving tail explicitly.
    expect_true(max(abs(direct$contracted[1, ] - expected[1, ])) <
                2e-10 * max(abs(expected[1, ])))
  }
}

check_trace(multinomial_logistic_normal(3, sigma = 0, refcat = 2), extreme = TRUE)
check_trace(multinomial_logistic_normal(3, sigma = c(0, 0.2, 0, 0.4)), wt = NULL)
check_trace(multinomial_logistic_normal(3, dispersion = c(2, 1, 2, 1), refcat = "y3"))
check_trace(multinomial_logistic_normal(4, rank = 1, dispersion = "category"))
check_trace(multinomial_logistic_normal(29, rank = 1, sigma = 0, factor_nodes = 5))
# A 9 by 9 grid spans two 64-node workspaces. Change the anchor order too.
for (f in list(
  multinomial_logistic_normal(4, rank = 2, sigma = 0, factor_nodes = 9),
  multinomial_logistic_normal(4, rank = 2, dispersion = c(2, 1, 2, 1, 1),
                              refcat = 3, anchors = c(5, 2), factor_nodes = 9)
)) check_trace(f)

# Check REML traces against the packed route and independent differences
# of the coefficient Hessian. Use shared and empty predictor column lists,
# offsets, fractional and zero weights, and an incomplete final block.
check_gradient <- function(block, sigma) {
  previous <- options(inlaws.mln.stage = 7L)
  on.exit(options(previous))
  f <- multinomial_logistic_normal(3, rank = 1, nodes = 23L, factor_nodes = 21L,
                                    sigma = sigma, ncv_block_size = block)
  y <- matrix((seq_len(20) * 7) %% 5, ncol = 4L, byrow = TRUE)
  wt <- c(1, 0.8, 0, 1, 1.5)
  X <- cbind(1, seq(-1, 1, length.out = nrow(y)), matrix(1, nrow(y), f$nlp - 2L))
  attr(X, "lpi") <- c(list(1:2, c(2, 3), integer()), as.list(4:f$nlp))
  b <- c(0.1, -0.3, 0.2, if (is.null(sigma)) log(0.25), 0.18, 0.12, -0.16)
  off <- list(0.2, NULL, seq(-0.2, 0.1, length.out = nrow(y)))
  p <- length(b)
  db <- matrix(sin(seq_len(3 * p)), p)
  V <- crossprod(matrix(cos(seq_len(p * p)), p)) / p + diag(p)
  trace <- function() f$ll(y, X, b, wt, f, offset = off, deriv = 2L, fh = V, d1b = db)
  packed <- trace()
  options(inlaws.mln.stage = 8L)
  direct <- trace()
  expect_identical(direct[c("l", "l0", "lb", "lbb")], packed[c("l", "l0", "lb", "lbb")])
  expect_equal(direct$d1H, packed$d1H, tolerance = 1e-11)
  hess <- function(beta) f$ll(y, X, beta, wt, f, offset = off, deriv = 1L)$lbb
  h <- 1e-5
  numeric_trace <- apply(db, 2L, function(v)
    sum(V * (hess(b + h * v) - hess(b - h * v))) / (2 * h))
  expect_equal(direct$d1H, numeric_trace, tolerance = 1e-7)

  # An explicit request for row derivatives still needs the packed array.
  keep <- f$ll(y, X, b, wt, f, offset = off, deriv = 2L, fh = V, d1b = db, ncv = TRUE)
  expect_equal(direct$d1H, keep$d1H, tolerance = 1e-11)
  if (is.infinite(block)) expect_identical(ncol(keep$l3), as.integer(choose(p + 2, 3)))
  expect_error(f$ll(y, X, b, wt, f, deriv = 2L, fh = V[-1, ], d1b = db), "inverse Hessian")
}

for (size in c(2L, Inf)) {
  check_gradient(size, NULL)
  check_gradient(size, 0)
}

# The native boundary should reject inconsistent predictor dimensions.
f <- multinomial_logistic_normal(2)
expect_error(deriv(matrix(1, 1, 3), matrix(0, 1, 3), NULL, f, metric = matrix(1, 1, 5)),
             "trace metric")
expect_error(deriv(matrix(1, 1, 3), matrix(0, 1, 3), NULL, f, order = 2L,
                   metric = matrix(1, 1, 6)), "third derivatives")
