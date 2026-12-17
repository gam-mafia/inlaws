expect_close <- function(x, y, tol = 1e-7, info = NA_character_) {
  expect_length(x, length(y), info = info)
  expect_true(all(is.finite(x)), info = info)
  expect_true(all(is.finite(y)), info = info)
  expect_true(all(abs(x - y) <= tol * pmax(1, abs(x), abs(y))), info = info)
}

# Stan's beta-binomial mass and the brms structural-zero mixture.
reference <- function(y, trials, eta) {
  mu <- plogis(eta[, 1L])
  phi <- exp(eta[, 2L])
  zi <- plogis(eta[, 3L])
  a <- mu * phi
  b <- (1 - mu) * phi
  log_bb <- lchoose(trials, y) + lbeta(y + a, trials - y + b) - lbeta(a, b)
  log((1 - zi) * exp(log_bb) + zi * (y == 0L))
}

derivatives <- getFromNamespace(".zibb_derivatives", "inlaws")
counts <- rbind(
  c(0L, 0L),
  c(0L, 1L),
  c(1L, 1L),
  c(0L, 17L),
  c(4L, 17L),
  c(17L, 17L),
  c(0L, 80L),
  c(27L, 80L)
)
eta <- rbind(
  c(0, 0, 0),
  c(-1, 3, 0.7),
  c(0.6, -1, -2),
  c(-0.2, 1, -0.8),
  c(2, -1, 1),
  c(-1.7, 2, -0.7),
  c(1.1, 4, -3),
  c(-0.8, 2, 0.8)
)
actual <- derivatives(counts[, 1L], counts[, 2L], eta)
expect_close(actual$l0, reference(counts[, 1L], counts[, 2L], eta))

# Differentiate only the independent log likelihood, using tensor products of
# nine-point stencils. The grid is shared by all derivative orders.
points <- -4:4
h <- 0.025
weights <- solve(
  outer(0:8, points, function(k, x) x^k / factorial(k)),
  diag(9L)[, 1:5]
)
index <- as.matrix(expand.grid(
  seq_along(points),
  seq_along(points),
  seq_along(points)
))
grid <- matrix(points[index], ncol = 3L) * h
for (i in seq_len(nrow(counts))) {
  values <- reference(
    counts[i, 1L],
    counts[i, 2L],
    sweep(grid, 2L, eta[i, ], `+`)
  )
  for (order in 1:4) {
    power <- do.call(
      rbind,
      lapply(order:0, function(a) {
        b <- (order - a):0
        cbind(a, b, order - a - b)
      })
    )
    expected <- apply(power, 1L, function(p) {
      w <- weights[cbind(index[, 1L], p[1L] + 1L)] *
        weights[cbind(index[, 2L], p[2L] + 1L)] *
        weights[cbind(index[, 3L], p[3L] + 1L)]
      sum(w * (values - actual$l0[i])) / h^order
    })
    block <- actual[[paste0("l", order)]]
    expect_close(
      block[i, ],
      expected,
      8e-6,
      info = paste("i", i, "order", order)
    )
    expect_true(all(block[1L, ] == 0), info = paste("i", i, "order", order))
    expect_true(
      all(block[2:3, power[, 2L] > 0L] == 0),
      info = paste("i", i, "order", order)
    )
  }
}

# Extreme predictor regimes retain finite log likelihoods and derivatives.
extreme <- rbind(
  c(-700, -700, -700),
  c(700, 700, -700),
  c(-700, 700, 700),
  c(700, -700, 700)
)
expect_true(all(is.finite(unlist(derivatives(
  c(2, 0, 10, 4),
  rep(10, 4),
  extreme
)))))
expect_close(
  derivatives(0, 10, matrix(c(qlogis(.3), log(4), -700), 1L))$l0,
  reference(0, 10, matrix(c(qlogis(.3), log(4), -700), 1L))
)
