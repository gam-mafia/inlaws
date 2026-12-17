source("helpers.R", local = TRUE)

differentiate <- function(f, x, j, h = 1e-4) {
  e <- numeric(length(x))
  e[j] <- h
  (f(x - 2 * e) - 8 * f(x - e) + 8 * f(x + e) - f(x + 2 * e)) / (12 * h)
}
natural <- getFromNamespace(".betals_derivatives", "inlaws")

# Every predictor derivative is checked against a derivative of the preceding
# order. Include small shapes, near-boundary means, and the Stirling transition.
grid <- expand.grid(
  y = c(1e-7, 0.1, 0.5, 0.9, 1 - 1e-7),
  eta = c(-12, -2, 0, 2, 12),
  phi = c(1e-4, 0.1, 2, 16, 32, 100, 1e5)
)
eta <- cbind(grid$eta, log(grid$phi))
dd <- natural(grid$y, eta, 4L)
for (r in 1:4) {
  for (q in 0:r) {
    p <- r - q
    coordinate <- if (p) 1L else 2L
    qq <- q - (coordinate == 2L)
    f <- function(z) {
      candidate <- eta
      candidate[, coordinate] <- candidate[, coordinate] + z
      prev <- natural(grid$y, candidate, r - 1L)
      if (r == 1L) prev$l0 else prev[[r]][, qq + 1L]
    }
    fd <- differentiate(f, 0, 1)
    # Rowwise tolerances prevent large derivatives from hiding failures elsewhere.
    expect_true(
      all(
        abs(fd - dd[[r + 1L]][, q + 1L]) <=
          2e-05 * pmax(1, abs(fd), abs(dd[[r + 1L]][, q + 1L]))
      ),
      info = paste("r", r, "q", q)
    )
  }
}

# Independent mean score/Hessian and precision derivatives from betar().
y <- c(0.02, 0.2, 0.6, 0.98)
mu <- c(0.01, 0.3, 0.5, 0.9)
phi <- c(0.1, 2, 10, 100)
z <- natural(y, cbind(qlogis(mu), log(phi)))
ref <- mgcv::betar()$Dd(y, mu, log(phi), rep(1, 4), level = 2)
m1 <- mu * (1 - mu)
m2 <- m1 * (1 - 2 * mu)
expect_max_error(z$l1[, 1], -ref$Dmu * m1 / 2, tolerance = 2e-06)
expect_max_error(
  z$l2[, 1],
  -(ref$Dmu2 * m1^2 + ref$Dmu * m2) / 2,
  tolerance = 2e-06
)
expect_max_error(z$l1[, 2], -ref$Dth / 2, tolerance = 2e-06)
expect_max_error(z$l2[, 3], -ref$Dth2 / 2, tolerance = 2e-06)
expect_max_error(z$l2[, 2], -ref$Dmuth * m1 / 2, tolerance = 2e-06)

# At the symmetric mean, precision curvature remains small and nonzero even
# when the leading gamma terms would cancel to floating-point zero.
for (phi in c(1e6, 1e10, 1e14)) {
  z <- natural(0.5, matrix(c(0, log(phi)), 1))
  expect_max_error(
    z$l1[, 2],
    0.5 + 0.25 / phi,
    tolerance = 1e-12,
    info = paste("precision", phi)
  )
  expect_max_error(
    z$l2[, 3] * phi,
    -0.25,
    tolerance = 1e-10,
    info = paste("precision", phi)
  )
  expect_max_error(
    z$l3[, 4] * phi,
    0.25,
    tolerance = 1e-10,
    info = paste("precision", phi)
  )
  expect_max_error(
    z$l4[, 5] * phi,
    -0.25,
    tolerance = 1e-10,
    info = paste("precision", phi)
  )
  expect_max_error(
    c(z$l1[, 1], z$l3[, 1]),
    c(0, 0),
    tolerance = 1e-12,
    info = paste("precision", phi)
  )
}

# Check link transformations and coefficient-level contractions, with offsets,
# fractional weights, and a zero-weight row. Use separate predictor coefficients.
set.seed(130)
n <- 12L
X <- cbind(1, seq(-1, 1, length.out = n), rnorm(n), 1, runif(n))
attr(X, "lpi") <- list(1:3, 4:5)
beta <- c(0.2, 0.1, -0.1, log(10), 0.2)
y <- rep(c(0.05, 0.2, 0.5, 0.9), 3)
w <- c(0, 0.4, rep(1, 5), rep(2, 5))
off <- list(runif(n, -0.2, 0.2), runif(n, -0.4, 0.4))
fam <- betals()
ll <- function(b, deriv = 1L, ...) {
  fam$ll(y, X, b, w, fam, offset = off, deriv = deriv, ...)
}
first <- ll(beta)
for (j in seq_along(beta)) {
  expect_max_error(
    first$lb[j],
    differentiate(function(b) ll(b, 0)$l, beta, j),
    tolerance = 2e-06,
    info = paste("column", j)
  )
  expect_max_error(
    first$lbb[, j],
    differentiate(function(b) ll(b)$lb, beta, j),
    tolerance = 2e-06,
    info = paste("column", j)
  )
}
directions <- matrix(rnorm(10), 5, 2)
second <- matrix(rnorm(15), 5, 3)
V <- crossprod(matrix(rnorm(25), 5)) + diag(5)
R <- chol(solve(V), pivot = TRUE)
full <- ll(beta, 4, d1b = directions, d2b = second, fh = R, D = rep(1, 5))
contracted <- ll(beta, 2, d1b = directions, fh = V)
for (j in 1:2) {
  fd <- differentiate(
    function(a) ll(beta + a * directions[, j])$lbb,
    0,
    1,
    h = 1e-4
  )
  expect_max_error(
    full$d1H[[j]],
    fd,
    tolerance = 2e-06,
    info = paste("column", j)
  )
  expect_max_error(
    contracted$d1H[j],
    sum(V * fd),
    tolerance = 2e-06,
    info = paste("column", j)
  )
}
kk <- 0L
for (j in 1:2) {
  for (k in j:2) {
    kk <- kk + 1L
    # Differentiate the third derivative contraction and add the change in the
    # coefficient direction induced by second derivatives of beta(rho).
    fd <- differentiate(
      function(a) {
        ll(beta + a * directions[, k], 3, d1b = directions)$d1H[[j]]
      },
      0,
      1,
      h = 1e-4
    )
    fd <- fd +
      differentiate(function(a) ll(beta + a * second[, kk])$lbb, 0, 1, h = 1e-4)
    expect_max_error(
      full$trHid2H[kk],
      sum(V * fd),
      tolerance = 1e-5,
      info = paste("j", j, "k", k)
    )
  }
}
# Sandwich is the cross-product of weighted individual coefficient scores.
scores <- t(vapply(
  seq_len(n),
  function(i) {
    wi <- numeric(n)
    wi[i] <- w[i]
    fam$ll(y, X, beta, wi, fam, offset = off, deriv = 1)$lb
  },
  numeric(5)
))
expect_max_error(
  fam$sandwich(y, X, beta, w, fam, off),
  crossprod(scores),
  tolerance = 2e-06
)
# Omitting a zero-weight row must give exactly the same likelihood.
X1 <- X[-1, , drop = FALSE]
attr(X1, "lpi") <- attr(X, "lpi")
omitted <- fam$ll(
  y[-1],
  X1,
  beta,
  w[-1],
  fam,
  offset = lapply(off, `[`, -1),
  deriv = 1
)
expect_max_error(first$l, omitted$l, tolerance = 2e-06)
expect_max_error(first$lb, omitted$lb, tolerance = 2e-06)
expect_max_error(first$lbb, omitted$lbb, tolerance = 2e-06)
# Explicit eta and coefficient construction agree, including offsets.
jj <- attr(X, "lpi")
eta <- sapply(1:2, function(j) {
  drop(
    X[, jj[[j]], drop = FALSE] %*%
      beta[jj[[j]]]
  ) +
    off[[j]]
})
expect_max_error(
  first$l,
  fam$ll(y, X, beta, w, fam, eta = eta)$l,
  tolerance = 2e-06
)
eta[1, ] <- c(Inf, -Inf)
expect_max_error(
  first$l,
  fam$ll(y, X, beta, w, fam, eta = eta)$l,
  tolerance = 2e-06
)
