# Check tail probabilities and every partial derivative through order four.
# For a partial of order k, difference order k - 1 in each possible direction.

evaluate <- getFromNamespace(".cgammals_eval", "inlaws")

take <- function(r, a, b) {
  r$ell[, which(r$powers[, 1] == a & r$powers[, 2] == b)] *
    factorial(a) *
    factorial(b)
}
check_derivatives <- function(shapes) {
  for (shape in shapes) {
    bound <- c(0.001, 0.1, 0.9, 1, 1.1, 2, 10, 100)
    y <- rbind(
      cbind(bound, -Inf),
      cbind(bound, Inf),
      cbind(bound, bound * (1 + 1e-9)),
      cbind(0, 0.2),
      cbind(0, Inf)
    )
    u <- rep(0, nrow(y))
    t <- rep(-log(shape), nrow(y))
    r <- evaluate(y, u, t, 4L)
    h <- 2e-5
    ap <- evaluate(y, u + h, t, 3L)
    am <- evaluate(y, u - h, t, 3L)
    tp <- evaluate(y, u, t + h, 3L)
    tm <- evaluate(y, u, t - h, 3L)
    for (degree in 1:4) {
      for (b in 0:degree) {
        a <- degree - b
        if (a) {
          expect_reference_equal(
            take(r, a, b),
            (take(ap, a - 1, b) - take(am, a - 1, b)) / (2 * h),
            tolerance = 2e-4,
            info = paste(
              "shape",
              shape,
              "degree",
              degree
            )
          )
        }
        if (b) {
          expect_reference_equal(
            take(r, a, b),
            (take(tp, a, b - 1) - take(tm, a, b - 1)) / (2 * h),
            tolerance = 2e-4,
            info = paste(
              "shape",
              shape,
              "degree",
              degree
            )
          )
        }
      }
    }
    expect_reference_equal(
      r$ell[1:8, 1],
      pgamma(bound, shape, rate = shape, log.p = TRUE),
      tolerance = 1e-12,
      info = paste("shape", shape)
    )
    expect_reference_equal(
      r$ell[9:16, 1],
      pgamma(bound, shape, rate = shape, lower.tail = FALSE, log.p = TRUE),
      tolerance = 1e-12,
      info = paste("shape", shape)
    )
    expect_true(
      all(r$ell[nrow(y), ] == 0),
      info = paste("shape", shape)
    )
  }
}
