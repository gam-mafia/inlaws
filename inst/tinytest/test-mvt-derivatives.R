source("helpers-mvt.R", local = TRUE)

# Check all packed derivatives, including correlations in the same row of
# the Cholesky factor and df below both finite-moment thresholds.
derivatives <- getFromNamespace(".mvt_derivatives", "inlaws")
set.seed(640)
for (D in 2:3) {
  q <- 2L * D + 1L + choose(D, 2L)
  y <- matrix(runif(3L * D, -0.8, 0.8), 3L)
  eta <- matrix(runif(3L * q, -0.6, 0.6), 3L)
  eta[, 2L * D + 1L] <- log(c(0.7, 1.7, 12))
  wt <- c(0.7, 2, 0)
  tri <- mvt(D, min.df = 0)$tri
  evaluate <- function(eta, order) derivatives(y, eta, wt, tri, 0, order)
  d <- evaluate(eta, 3L)
  reference <- function(eta) wt * log_density(y, eta, min.df = 0)
  expect_close(d$l0, reference(eta), 1e-11, info = paste("dimension", D))
  expect_close(d$l, sum(reference(eta)), 1e-11, info = paste("dimension", D))
  expect_true(all(d$l1[3L, ] == 0), info = paste("dimension", D))
  expect_true(all(d$l2[3L, ] == 0), info = paste("dimension", D))
  expect_true(all(d$l3[3L, ] == 0), info = paste("dimension", D))
  h <- 1e-5
  for (j in seq_len(q)) {
    plus <- minus <- eta
    plus[, j] <- plus[, j] + h
    minus[, j] <- minus[, j] - h
    a <- evaluate(plus, 2L)
    b <- evaluate(minus, 2L)
    expect_close(
      d$l1[, j],
      (reference(plus) - reference(minus)) / (2 * h),
      info = paste("predictor", j)
    )
    expect_close(
      d$l2[, tri$i2[j, ], drop = FALSE],
      (a$l1 - b$l1) / (2 * h),
      info = paste("predictor", j)
    )
    for (k in seq_len(q)) {
      columns <- tri$i2[k, ]
      expect_close(
        d$l3[, tri$i3[j, k, ], drop = FALSE],
        (a$l2[, columns, drop = FALSE] - b$l2[, columns, drop = FALSE]) /
          (2 * h),
        info = paste("j", j, "k", k)
      )
    }
  }
}
