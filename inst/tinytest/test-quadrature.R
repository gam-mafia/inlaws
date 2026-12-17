quadrature <- getFromNamespace(".gauss_legendre", "inlaws")

# The n-point rule integrates polynomials through degree 2*n - 1 exactly.
# These checks provide independent references without a statmod dependency.
for (n in c(1L, 2L, 3L, 12L, 16L)) {
  rule <- quadrature(n)
  x <- rule$nodes
  w <- rule$weights
  expect_length(x, n, info = paste("n", n))
  expect_length(w, n, info = paste("n", n))
  expect_true(all(is.finite(x)), info = paste("n", n))
  expect_true(all(is.finite(w)), info = paste("n", n))
  expect_true(all(abs(x) < 1), info = paste("n", n))
  expect_true(all(diff(x) > 0), info = paste("n", n))
  expect_true(all(w > 0), info = paste("n", n))
  expect_true(max(abs(x + rev(x))) < 1e-13, info = paste("n", n))
  expect_true(max(abs(w - rev(w))) < 1e-13, info = paste("n", n))
  for (degree in 0:(2L * n - 1L)) {
    expected <- if (degree %% 2L) 0 else 2 / (degree + 1)
    expect_true(
      abs(sum(w * x^degree) - expected) < 1e-13,
      info = paste("n", n, "degree", degree)
    )
  }
  # Nodes are roots of the degree-n Legendre polynomial (three-term recurrence).
  previous <- rep(1, n)
  current <- x
  if (n > 1L) {
    for (k in 2:n) {
      next_value <- ((2 * k - 1) * x * current - (k - 1) * previous) / k
      previous <- current
      current <- next_value
    }
  }
  expect_true(max(abs(current)) < 1e-12, info = paste("n", n))

  # Cached rules are stable and cannot be corrupted by editing a returned list.
  expect_identical(rule, quadrature(as.double(n)), info = paste("n", n))
  rule$nodes[1] <- 100
  rule$weights[1] <- 100
  expect_identical(
    quadrature(n),
    list(nodes = x, weights = w),
    info = paste("n", n)
  )
}

# A known two-node rule and a smooth non-polynomial integral.
rule <- quadrature(2L)
expect_true(max(abs(rule$nodes - c(-1, 1) / sqrt(3))) < 1e-14)
expect_true(max(abs(rule$weights - 1)) < 1e-14)
for (n in c(12L, 16L)) {
  rule <- quadrature(n)
  expect_true(
    abs(sum(rule$weights * exp(rule$nodes)) - (exp(1) - exp(-1))) < 1e-13,
    info = paste("n", n)
  )
}
for (bad in list(0, -1, 1.5, NA_real_, Inf, numeric(), c(12, 16), "12", TRUE)) {
  expect_error(quadrature(bad), info = paste("bad", paste(bad, collapse = ",")))
}
