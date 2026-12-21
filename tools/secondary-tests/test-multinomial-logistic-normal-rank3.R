directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-ncv-neighbourhoods.R"), local = TRUE)

# Fit a smooth for the first log ratio alongside three residual factors.
# The reference lies between the nonzero loading rows in response order.
set.seed(8215)
n <- 48L
d <- data.frame(x = runif(n), z = runif(n, -1, 1))
B <- 0.65 * rbind(a = c(-0.2, 0.3, 0.35), b = c(0.5, 0.05, 0.09),
                  c = c(0, 0, 0), d = c(0.1, -0.5, 0.15),
                  e = c(-0.3, 0.17, -0.1), f = c(-0.1, -0.1, -0.5))
U <- matrix(rnorm(n * 3L), n)
mu <- cbind(sin(6 * d$x), -0.1, 0, 0.25 * d$z, -0.2, 0.1)
logits <- mu + tcrossprod(U, B)
N <- sample(95:145, n, replace = TRUE)
d$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1L, N[i], exp(logits[i, ])))
}, integer(6L)))
colnames(d$y) <- rownames(B)

for (label in c("REML", "efs", "NCV", "QNCV")) {
  cv <- label %in% c("NCV", "QNCV")
  method <- if (cv) label else "REML"
  anchors <- if (label == "efs") c("d", "f", "b")
  f <- multinomial_logistic_normal(5L, sigma = 0, rank = 3L, refcat = "c",
                                   anchors = anchors, factor_nodes = 7L,
                                   ncv_block_size = 21L)
  form <- multinomial_logistic_normal_formula(y ~ 1, f)
  form[[1L]] <- y ~ s(x, k = 4)
  form[[3L]] <- ~ z
  nei <- if (cv) grouped_neighbours(n)
  fit <- gam(form, family = f, data = d, method = method, nei = nei,
             optimizer = if (label == "efs") "efs" else c("outer", "bfgs"))
  check_neighbourhood_fit(fit, method, label, ncv = cv)
  expect_length(fit$sp, 1L)
  expect_true(deviance(fit) < fit$null.deviance)
  mass <- multinomial_logistic_normal_log_mass(fit, d$y)
  expect_numeric_equal(logLik(fit), sum(mass), 1e-8)

  A <- multinomial_logistic_normal_loadings(fit)
  pivot <- fit$family$anchor.categories
  if (length(anchors)) expect_identical(pivot, anchors)
  P <- A[pivot, ]
  expect_identical(dim(P), c(3L, 3L))
  expect_true(all(P[upper.tri(P)] == 0) && all(diag(P) > 0))
  expect_true(all(A["c", ] == 0))
  V <- multinomial_logistic_normal_covariance(fit)[1L, , ]
  expect_numeric_equal(V, tcrossprod(A[-3L, ]), 1e-10)
  if (label == "REML") {
    reml <- fit
    reference <- V
  } else if (label == "efs") {
    # Compare covariance on log ratios across two anchor orderings.
    expect_true(max(abs(V - reference)) < 0.005)
    expect_true(abs(log(fit$sp / reml$sp)) < 0.1)
  }

  # The neighbourhoods reverse prediction order within deletion groups.
  # Check the held-out joint mass or its directional Taylor expansion.
  if (!cv) next
  rows <- nei$d
  full <- fitted(fit)[rows, , drop = FALSE]
  change <- attr(fit$NCV, "eta.cv") - full
  expect_true(max(abs(change[, 6:17])) > 1e-3)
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

# Rotate all three loadings, the posterior mean scores and the full
# score covariance. Their contribution in logit coordinates is invariant.
A <- multinomial_logistic_normal_loadings(reml)
scores <- multinomial_logistic_normal_scores(reml)
expect_identical(dim(scores$mean), c(n, 3L))
expect_identical(dim(scores$covariance), c(n, 3L, 3L))
for (rotation in c("principal", "varimax", "procrustes")) {
  target <- if (rotation == "procrustes") B
  L <- multinomial_logistic_normal_loadings(reml, rotation = rotation, target = target)
  z <- multinomial_logistic_normal_scores(reml, rotation = rotation, target = target)
  expect_numeric_equal(tcrossprod(z$mean, L), tcrossprod(scores$mean, A), 1e-9)
  expect_numeric_equal(L %*% z$covariance[1, , ] %*% t(L),
                       A %*% scores$covariance[1, , ] %*% t(A), 1e-9)
  expect_numeric_equal(z$sd[1, ]^2, diag(z$covariance[1, , ]), 1e-9)
  if (rotation == "procrustes") {
    expect_true(cor(c(L), c(B)) > 0.9)
    expect_true(all(diag(cor(z$mean, U)) > 0.7))
  }
}
