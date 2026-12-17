source("helpers.R", local = TRUE)

differentiate <- function(f, x, j, h = 1e-4) {
  e <- numeric(length(x))
  e[j] <- h
  (f(x - 2 * e) - 8 * f(x - e) + 8 * f(x + e) - f(x + 2 * e)) / (12 * h)
}
jet <- getFromNamespace(".pig_lljet", "inlaws")
pmf <- getFromNamespace(".pig_logpmf", "inlaws")
idx <- getFromNamespace(".pig_index", "inlaws")
column <- function(p, q) (p + q) * (p + q + 1) / 2 + q + 1

# All mixed predictor derivatives through order four, with row-specific theta.
grid <- expand.grid(
  y = c(0, 1, 7, 40),
  mu = c(0.03, 2, 30),
  theta = c(1e-8, 0.05, 1, 10)
)
z <- jet(grid$y, grid$mu, log(grid$theta), predictor = TRUE)
expect_scaled_equal(
  z[, 1],
  pmf(grid$y, grid$mu, log(grid$theta)),
  tolerance = 1e-10
)
for (k in 2:15) {
  p <- idx[k, 1]
  q <- idx[k, 2]
  j <- if (p > 0) 1 else 2
  pp <- p - (j == 1)
  qq <- q - (j == 2)
  fn <- function(x) {
    jet(
      grid$y,
      grid$mu * exp(x[1]),
      log(grid$theta) + x[2],
      predictor = TRUE
    )[, column(pp, qq)] *
      factorial(pp) *
      factorial(qq)
  }
  expect_scaled_equal(
    differentiate(fn, c(0, 0), j),
    z[, k] * factorial(p) * factorial(q),
    tolerance = 2e-5,
    info = paste("index", k)
  )
}

# Coefficient-level contractions, offsets, fractional weights and zero weights.
set.seed(42)
n <- 14L
X <- cbind(1, seq(-1, 1, length.out = n), rnorm(n), 1, runif(n))
attr(X, "lpi") <- list(1:3, 4:5)
beta <- c(0.7, 0.1, -0.1, -0.2, 0.3)
y <- rep(c(0, 1, 4, 8), length.out = n)
w <- c(0, 0.4, rep(1, 6), rep(2, 6))
off <- list(runif(n, -0.2, 0.2), runif(n, -0.3, 0.3))
fam <- pigls()
ll <- function(b, deriv = 1, ...) {
  fam$ll(y, X, b, w, fam, offset = off, deriv = deriv, ...)
}
base <- ll(beta)
for (j in seq_along(beta)) {
  expect_scaled_equal(
    base$lb[j],
    differentiate(function(b) ll(b, 0)$l, beta, j),
    tolerance = 2e-5,
    info = paste("index", j)
  )
  expect_scaled_equal(
    base$lbb[, j],
    differentiate(function(b) ll(b)$lb, beta, j),
    tolerance = 2e-5,
    info = paste("index", j)
  )
}
directions <- matrix(rnorm(10), 5, 2)
second <- matrix(rnorm(15), 5, 3)
V <- crossprod(matrix(rnorm(25), 5)) + diag(5)
R <- chol(solve(V), pivot = TRUE)
full <- ll(beta, 4, d1b = directions, d2b = second, fh = R, D = rep(1, 5))
contracted <- ll(beta, 2, d1b = directions, fh = V)
for (j in 1:2) {
  fd <- differentiate(function(a) ll(beta + a * directions[, j])$lbb, 0, 1)
  expect_scaled_equal(
    full$d1H[[j]],
    fd,
    tolerance = 2e-5,
    info = paste("index", j)
  )
  expect_scaled_equal(
    contracted$d1H[j],
    sum(V * fd),
    tolerance = 2e-5,
    info = paste("index", j)
  )
}
kk <- 0L
for (j in 1:2) {
  for (k in j:2) {
    kk <- kk + 1L
    fd <- differentiate(
      function(a) ll(beta + a * directions[, k], 3, d1b = directions)$d1H[[j]],
      0,
      1
    ) +
      differentiate(function(a) ll(beta + a * second[, kk])$lbb, 0, 1)
    expect_scaled_equal(
      full$trHid2H[kk],
      sum(V * fd),
      tolerance = 2e-5,
      info = paste("j", j, "k", k)
    )
  }
}
scores <- t(vapply(
  seq_len(n),
  function(i) {
    wi <- numeric(n)
    wi[i] <- w[i]
    fam$ll(y, X, beta, wi, fam, offset = off, deriv = 1)$lb
  },
  numeric(5)
))
expect_scaled_equal(
  fam$sandwich(y, X, beta, w, fam, off),
  crossprod(scores),
  tolerance = 2e-5
)
eta <- cbind(
  drop(X[, 1:3] %*% beta[1:3]) + off[[1]],
  drop(X[, 4:5] %*% beta[4:5]) + off[[2]]
)
expect_scaled_equal(
  base$l,
  fam$ll(y, X, beta, w, fam, eta = eta)$l,
  tolerance = 2e-5
)
eta[1, ] <- c(Inf, -Inf)
expect_scaled_equal(
  base$l,
  fam$ll(y, X, beta, w, fam, eta = eta)$l,
  tolerance = 2e-5
)
Xs <- X[-1, , drop = FALSE]
attr(Xs, "lpi") <- attr(X, "lpi")
omit <- fam$ll(
  y[-1],
  Xs,
  beta,
  w[-1],
  fam,
  offset = lapply(off, `[`, -1),
  deriv = 1
)
expect_scaled_equal(base$l, omit$l, tolerance = 2e-5)
expect_scaled_equal(base$lb, omit$lb, tolerance = 2e-5)
expect_scaled_equal(base$lbb, omit$lbb, tolerance = 2e-5)
eta[2, ] <- c(1000, -1000)
expect_identical(fam$ll(y, X, beta, w, fam, eta = eta)$l, -Inf)

# Near-Poisson dispersion derivatives retain the small nonzero leading term.
for (th in c(1e-6, 1e-10, 1e-14)) {
  z <- jet(0, 2, log(th), predictor = TRUE)
  expect_scaled_equal(
    z[, 3] / th,
    2,
    tolerance = 2e-5,
    info = paste("th", th)
  )
  expect_scaled_equal(
    2 * z[, 6] / th,
    2,
    tolerance = 2e-5,
    info = paste("th", th)
  )
}
