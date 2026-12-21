directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-ncv-neighbourhoods.R"), local = TRUE)

# Full-rank factor models with fixed zero independent deviations. Each
# composition has its own total and one smooth on the first log ratio.
n <- 30L
for (label in c("REML", "efs", "NCV", "QNCV")) {
  r <- if (label == "efs") 5L else 4L
  level <- if (label == "QNCV") 5L else 4L
  set.seed(8121L + r)
  d <- data.frame(x = sample(seq(0, 1, length.out = n)))
  B <- 0.4 * diag(r)
  B[lower.tri(B)] <- rep_len(c(0.10, -0.07, 0.04), choose(r, 2))
  eta <- tcrossprod(matrix(rnorm(n * r), n), B)
  eta[, 1L] <- eta[, 1L] + sin(6 * d$x)
  totals <- 600L + sample(1:150, n)
  d$y <- t(vapply(seq_len(n), function(i) {
    drop(rmultinom(1L, totals[i], exp(c(0, eta[i, ]))))
  }, integer(r + 1L)))
  colnames(d$y) <- letters[seq_len(r + 1L)]

  cv <- label %in% c("NCV", "QNCV")
  method <- if (cv) label else "REML"
  solver <- if (label == "efs") "efs" else c("outer", "bfgs")
  f <- multinomial_logistic_normal(r, sigma = 0, rank = r, sparse_level = level,
    anchors = if (cv) letters[2:(r + 1L)], ncv_block_size = 12L,
    ncv_cache = if (label == "NCV") 8 else 0)
  form <- multinomial_logistic_normal_formula(y ~ 1, f)
  form[[1L]] <- y ~ s(x, k = 4)
  nei <- if (cv) grouped_neighbours(n)
  fit <- gam(form, family = f, data = d, method = method, optimizer = solver,
             nei = nei)
  check_neighbourhood_fit(fit, method, label, ncv = cv)
  expect_length(fit$sp, 1L)
  expect_identical(fit$family$rank, r)
  expect_true(deviance(fit) < fit$null.deviance)
  mass <- multinomial_logistic_normal_log_mass(fit, d$y)
  expect_numeric_equal(logLik(fit), sum(mass), 1e-8)

  A <- multinomial_logistic_normal_loadings(fit)
  pivot <- fit$family$anchor.categories
  if (cv) expect_identical(pivot, colnames(d$y)[-1L])
  P <- A[pivot, ]
  expect_identical(dim(P), c(r, r))
  expect_true(all(P[upper.tri(P)] == 0) && all(diag(P) > 0))
  expect_true(all(A[1L, ] == 0))
  V <- multinomial_logistic_normal_covariance(fit)[1L, , ]
  expect_numeric_equal(V, tcrossprod(A[-1L, ]), 1e-10)
  expect_true(min(eigen(V, symmetric = TRUE, only.values = TRUE)$values) > 0.001)

  # Hold out three complete compositions at once. The neighbourhoods
  # reverse the prediction order within each group. Loading changes must
  # enter the joint log mass and the directional Taylor approximation.
  if (!cv) next
  rows <- nei$d
  full <- fitted(fit)[rows, , drop = FALSE]
  change <- attr(fit$NCV, "eta.cv") - full
  expect_true(max(abs(change[, -seq_len(r)])) > 1e-3)
  criterion <- function(a) {
    fit$family$ll(d$y[rows, ], NULL, NULL, NULL, fit$family, eta = full + a * change)$l
  }
  if (method == "NCV") {
    expect_numeric_equal(fit$NCV, -criterion(1), 1e-9)
  } else {
    h <- 0.001
    left <- criterion(-h)
    right <- criterion(h)
    mid <- criterion(0)
    approx <- mid + (right - left) / (2 * h) + (right + left - 2 * mid) / (2 * h^2)
    expect_true(abs(fit$NCV + approx) < 1e-3)
  }
}
