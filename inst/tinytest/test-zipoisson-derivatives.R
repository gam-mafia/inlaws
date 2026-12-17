zip_derivatives <- getFromNamespace(".zip_derivatives", "inlaws")
# Scale each error by its reference derivative, using an absolute
# tolerance near zero. In particular a tiny component cannot be
# hidden by a much larger derivative in the same row.
expect_zip_equal <- function(actual, expected, info = NA_character_) {
  expect_length(actual, length(expected), info = info)
  scaled <- abs(actual - expected) / pmax(1, abs(expected))
  expect_true(all(is.finite(scaled)) && max(scaled) < 2e-10, info = info)
}

# Differentiate the probability formula symbolically, independently of the
# posterior-probability identities in the implementation.
d <- expand.grid(
  y = c(0, 1, 7, 31),
  u = log(c(0.02, 0.3, 1.7, 5, 18)),
  v = c(-12, -2, -0.1, 0, 0.7, 3, 12)
)
d$log_factorial <- lgamma(d$y + 1)
actual <- zip_derivatives(d$y, cbind(d$u, d$v), 4L)
zero_mass <- quote(log((exp(v) + exp(-exp(u))) / (1 + exp(v))))
positive_mass <- quote(y * u - exp(u) - log_factorial - log(1 + exp(v)))
symbolic <- function(ex, a, b) {
  for (j in seq_len(a)) {
    ex <- stats::D(ex, "u")
  }
  for (j in seq_len(b)) {
    ex <- stats::D(ex, "v")
  }
  eval(ex, d)
}
for (r in 0:4) {
  for (b in 0:r) {
    a <- r - b
    expected <- ifelse(
      d$y == 0,
      symbolic(zero_mass, a, b),
      symbolic(positive_mass, a, b)
    )
    value <- if (r == 0) actual$l0 else actual[[r + 1L]][, b + 1L]
    expect_zip_equal(
      value,
      expected,
      info = paste("mean order", a, "zero order", b)
    )
  }
}

# Both mixture tails can be below the smallest representable probability while
# their log masses and likelihood derivatives remain finite.
large <- zip_derivatives(c(0, 0, 1), cbind(log(800), c(-1000, -700, 1000)), 4L)
expect_zip_equal(large$l0, c(-800, -700, dpois(1, 800, log = TRUE) - 1000))
expect_zip_equal(large$l1, rbind(c(-800, 0), c(0, 1), c(-799, -1)))
expect_true(all(is.finite(unlist(large))))
u <- log(800)
lambda <- exp(u)
balanced <- zip_derivatives(0, cbind(u, -lambda), 4L)
expect_zip_equal(balanced$l0 + lambda, log(2))
expect_zip_equal(balanced$l1, c(-lambda / 2, 0.5))

# At a tiny mean, the v derivatives of a zero cannot be obtained by naively
# subtracting nearly equal posterior and prior Bernoulli derivatives.
u <- -50
lambda <- exp(u)
tiny <- zip_derivatives(
  c(0, 0, 0, 1, 1),
  rbind(c(u, 0), c(u, -1e20), c(u, 100), c(-745, 0), c(-1000, 0)),
  4L
)
expect_zip_equal(tiny$l0[1:2] / lambda, c(-0.5, -1))
expect_zip_equal(tiny$l1[1, ] / lambda, c(-0.5, 0.25))
expect_zip_equal(tiny$l2[1, ] / lambda, c(-0.5, 0.25, 0))
expect_zip_equal(tiny$l2[1, 3] / lambda^2, -1 / 16)
expect_zip_equal(tiny$l3[1, ] / lambda, c(-0.5, 0.25, 0, -0.125))
expect_zip_equal(tiny$l4[1, ] / lambda, c(-0.5, 0.25, 0, -0.125, 0))
expect_zip_equal(tiny$l0[3] / exp(u - 100), -1)
expect_zip_equal(tiny$l1[3, ] / exp(u - 100), c(-1, 1))
expect_zip_equal(tiny$l0[4:5], c(-745, -1000) - log(2))
expect_true(all(is.finite(unlist(tiny))))

limit <- zip_derivatives(
  c(0, 0, 1, 1, 1),
  rbind(c(-Inf, -Inf), c(-Inf, Inf), c(-Inf, 0), c(0, Inf), c(0, -Inf))
)
expect_identical(limit$l0[1:4], c(0, 0, -Inf, -Inf))
expect_zip_equal(limit$l0[5], -1)
