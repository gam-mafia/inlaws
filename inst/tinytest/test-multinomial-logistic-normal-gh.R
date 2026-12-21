native <- getFromNamespace(".mln_gh", "inlaws")
reference <- getFromNamespace(".inlaws_gamlss_gh", "inlaws")
tri <- getFromNamespace(".dirmult_tri", "inlaws")

# Exercise packed derivatives independently of the quadrature. Shared
# columns must accumulate contributions from multiple predictor blocks.
set.seed(10002)
jj <- list(1:3, c(3, 4), 5L, 6:7, c(1, 5, 7))
k <- length(jj)
p <- max(unlist(jj))
family <- list(tri = tri(k))
for (n in c(1L, 17L)) for (m in c(1L, 4L)) {
  X <- matrix(rnorm(n * p), n, p)
  attr(X, "lpi") <- jj
  z <- list(
    l1 = matrix(rnorm(n * k), n),
    l2 = matrix(rnorm(n * choose(k + 1, 2)), n),
    l3 = matrix(rnorm(n * choose(k + 2, 3)), n)
  )
  db <- matrix(rnorm(p * m), p)
  V <- crossprod(matrix(rnorm(p * p), p))
  for (order in 0:2) {
    got <- native(X, z, family, db, order, V)
    target <- reference(X, jj, z$l1, z$l2, family$tri$i2, z$l3,
      family$tri$i3, d1b = db, deriv = order, fh = V)
    expect_equal(got, target, tolerance = 1e-10,
                 info = paste(n, "rows,", m, "smooths, order", order))
    if (order == 1L) traces <- got$d1H
  }
  # The fast REML traces avoid materialising the matrices required by NCV.
  full_traces <- vapply(got$d1H, function(H) sum(V * H), numeric(1L))
  expect_equal(traces, full_traces, tolerance = 1e-10)
}

# Sandwich estimates take the R path. Reject incompatible native inputs
# before accessing packed arrays or coefficient blocks.
expect_equal(native(X, z, family, sandwich = TRUE),
             reference(X, jj, z$l1, z$l2, family$tri$i2, sandwich = TRUE))
expect_error(native(X, z, family, db[-1L, ], 2L), "coefficient derivative")
expect_error(native(X, z, family, db, 1L, V[-1L, ]), "inverse Hessian")
z$l3 <- z$l3[, -1L]
expect_error(native(X, z, family, db, 2L), "third derivative")
attr(X, "lpi")[[1L]] <- c(1, 2, p + 1)
expect_error(native(X, z, family), "predictor column index")

# A row block contributes a separate score and Hessian but accumulates
# Hessian derivatives privately. Shared columns must be added within
# each block in the same order as in the original matrix reductions.
accumulate <- getFromNamespace(".mln_gh_accumulate", "inlaws")
for (columns in list(jj, list(1:2, 3L, integer(), 4:6, 7L))) {
  state <- target <- NULL
  for (size in c(5L, 3L, 1L)) {
    X <- matrix(rnorm(size * p), size, p)
    attr(X, "lpi") <- columns
    z <- list(l1 = matrix(rnorm(size * k), size),
              l2 = matrix(rnorm(size * choose(k + 1, 2)), size),
              l3 = matrix(rnorm(size * choose(k + 2, 3)), size))
    part <- native(X, z, family, db, 2L)
    target <- if (is.null(target)) part$d1H else Map(`+`, target, part$d1H)
    got <- accumulate(X, z, db, state, size == 1L)
    expect_identical(got$lb, part$lb)
    expect_identical(got$lbb, part$lbb)
    if (!is.null(state))
      expect_error(accumulate(X, z, db, state, TRUE), "expired derivative accumulator")
    state <- got$d1H
  }
  expect_identical(got$d1H, target)
}
state <- accumulate(X, z, db, NULL, FALSE)$d1H
expect_error(accumulate(X, z, db[, 1L, drop = FALSE], state, TRUE),
             "Inconsistent smoothing directions")
expect_error(accumulate(X, z, db, got$d1H, TRUE), "Invalid or expired")
