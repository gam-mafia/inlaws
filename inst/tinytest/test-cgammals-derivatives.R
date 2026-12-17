source("helpers.R", local = TRUE)

response <- getFromNamespace(".cgammals_response", "inlaws")
source("helpers-cgammals-derivatives.R", local = TRUE)

# Use small and moderate shapes on both sides of the exponential limit.
check_derivatives(c(0.2, 1, 10))

# Independently integrate density derivatives for dispersion through order four.
# Here the derivative polynomials are assembled from the analytic gamma density,

# independently of the incomplete-gamma recurrence and Taylor arithmetic.
for (shape in c(0.7, 2, 20)) {
  for (bounds in list(c(0, 0.2), c(0.3, 2), c(4, Inf))) {
    mu <- 1.3
    yy <- matrix(bounds, 1L)
    r <- evaluate(yy, log(mu), -log(shape), 4L)
    lp <- r$ell[1, 1]
    density_derivative <- function(y, degree) {
      z <- y / mu
      A <- log(shape) + 1 - digamma(shape) + log(z) - z
      s1 <- -shape * A
      s2 <- -s1 + shape - shape^2 * trigamma(shape)
      s3 <- -s2 -
        shape +
        2 * shape^2 * trigamma(shape) +
        shape^3 * psigamma(shape, 2)
      s4 <- -s3 +
        shape -
        4 * shape^2 * trigamma(shape) -
        5 * shape^3 * psigamma(shape, 2) -
        shape^4 * psigamma(shape, 3)
      bell <- switch(
        degree,
        s1,
        s2 + s1^2,
        s3 + 3 * s1 * s2 + s1^3,
        s4 + 4 * s1 * s3 + 3 * s2^2 + 6 * s1^2 * s2 + s1^4
      )
      exp(dgamma(y, shape, scale = mu / shape, log = TRUE) - lp) * bell
    }
    d <- vapply(
      1:4,
      function(k) {
        integrate(
          density_derivative,
          bounds[1],
          bounds[2],
          degree = k,
          rel.tol = 1e-8,
          subdivisions = 1000
        )$value
      },
      numeric(1)
    )
    expected <- c(
      d[1],
      d[2] - d[1]^2,
      d[3] - 3 * d[1] * d[2] + 2 * d[1]^3,
      d[4] - 4 * d[1] * d[3] - 3 * d[2]^2 + 12 * d[1]^2 * d[2] - 6 * d[1]^4
    )
    expect_reference_equal(
      vapply(1:4, function(k) take(r, 0, k), numeric(1)),
      expected,
      tolerance = 1e-6,
      info = paste("shape", shape)
    )
  }
}

# Response contract and zero-weight safety, even with an extreme unused row.

for (y in list(
  0,
  -1,
  cbind(0, -Inf),
  cbind(2, 1),
  cbind(NA, Inf),
  matrix(1, 2, 3)
)) {
  expect_error(response(y))
}
fam <- cgammals()
y <- rbind(c(1, 1), c(.Machine$double.xmax, Inf))
X <- matrix(1, 2, 2)
l <- fam$ll(
  y,
  X,
  c(0, 0),
  c(1, 0),
  fam,
  deriv = 4,
  ncv = TRUE,
  eta = matrix(0, 2, 2)
)
expect_true(l$l0[2] == 0)
expect_true(all(l$l1[2, ] == 0))
expect_true(all(l$l4[2, ] == 0))
