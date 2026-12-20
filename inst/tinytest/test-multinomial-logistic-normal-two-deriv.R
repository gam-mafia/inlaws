source("helpers.R", local = TRUE)
derivatives <- getFromNamespace(".mln_deriv", "inlaws")
factor_derivatives <- getFromNamespace(".mln_factor_deriv", "inlaws")

# For three categories integrate the bivariate Gaussian log-ratio errors
# directly, even when both factors and independent logit errors contribute.
# If e is the error and V its covariance, q = V^-1 e gives the mean score.
# The complete Gaussian loading score is (q q' - V^-1) B. Given e, the
# factors have mean B' q and covariance I - B' V^-1 B.
axis <- seq(-8, 8, by = 0.1)
grid <- as.matrix(expand.grid(axis, axis))
mass <- as.vector(outer(dnorm(axis), dnorm(axis))) * 0.1^2
y <- rbind(c(0, 4, 8), c(5, 0, 2), c(0, 5, 205), c(105, 75, 320))
mu <- rbind(c(0, -0.2, 1), c(0, -1.5, -0.8), c(0, 1, 4), c(0, -0.4, 1))
load <- rbind(c(0.2, 0.35), c(-0.35, 0.2), c(0.1, -0.28))
w <- c(0.45, 1.7, 1.15, 1)
sigma <- c(0.25, 0.45, 0.2)
for (ref in 1:3) {
  A <- diag(3L)[-ref, ]
  A[, ref] <- -1
  B <- A %*% load
  V <- tcrossprod(B) + A %*% diag(sigma^2) %*% t(A)
  error <- grid %*% chol(V)
  q <- error %*% solve(V)
  means <- mu %*% t(A)

  # Changing the first anchor rotates both the loadings and the posterior
  # scores. Construct that rotation without calling the family helpers.
  for (anchor in 1:2) {
    u <- B[anchor, ] / sqrt(sum(B[anchor, ]^2))
    rotated <- B %*% cbind(u, c(-u[2L], u[1L]))
    map <- cbind(c(1L, 2L, 3L - anchor), c(1L, 1L, 2L))
    anchors <- (1:3)[-ref][c(anchor, 3L - anchor)]
    f <- multinomial_logistic_normal(2L, sigma = sigma, refcat = ref,
      rank = 2L, anchors = anchors, nodes = 15L, factor_nodes = 15L)
    expect_identical(dim(f$loading.map), c(3L, 2L))
    expect_true(all(f$loading.map == map))
    eta <- cbind(means, matrix(rotated[map], nrow(y), 3L, byrow = TRUE))
    z <- derivatives(y, eta, w, f, order = 1L)
    moments <- factor_derivatives(y, eta, w, f, 0L, scores = TRUE)$scores
    expect_identical(dim(moments$mean), c(nrow(y), 2L))
    expect_identical(dim(moments$covariance), c(nrow(y), 2L, 2L))
    for (i in seq_len(nrow(y))) {
      rate <- exp(sweep(error, 2L, means[i, ], "+"))
      prob <- dbinom(y[i, ref], sum(y[i, ]), 1 / (1 + rowSums(rate))) *
        dbinom(y[i, -ref][1L], sum(y[i, -ref]), rate[, 1L] / rowSums(rate))
      value <- sum(prob * mass)
      post <- prob * mass / value
      gradient <- (crossprod(q, post * q) - solve(V)) %*% rotated
      score <- c(colSums(post * q), gradient[map])
      expect_reference_equal(z$l0[i], log(value), tolerance = 1e-8)
      expect_reference_equal(z$l1[i, ], w[i] * score, tolerance = 1e-7)
      conditional <- q %*% rotated
      m <- colSums(post * conditional)
      delta <- sweep(conditional, 2L, m, "-")
      S <- diag(2L) - crossprod(rotated, solve(V, rotated)) +
        crossprod(delta, post * delta)
      expect_reference_equal(moments$mean[i, ], m, tolerance = 1e-7)
      expect_reference_equal(moments$covariance[i, , ], S, tolerance = 1e-7)
    }
    if (ref == 1L && anchor == 1L) {
      baseline <- z$l0
      default <- multinomial_logistic_normal(2L, sigma = sigma, rank = 2L)
      d <- derivatives(y, eta, w, default, order = 1L)
      expect_reference_equal(d$l0, baseline, tolerance = 1e-7)
      expect_reference_equal(d$l1, z$l1, tolerance = 5e-6)
    }
    expect_reference_equal(z$l0, baseline, tolerance = 1e-8)
    expect_reference_equal(z$l, sum(w * baseline), tolerance = 1e-8)
  }
}

# Check every packed partial, including terms mixing the two factors, by
# differentiating the preceding order in each predictor direction.
check_differences <- function(y, eta, w, family) {
  p <- ncol(eta)
  tri <- mgcv::trind.generator(p, reverse = FALSE)
  z <- derivatives(y, eta, w, family, order = 3L)
  for (d in 1:3) {
    ld <- z[[paste0("l", d)]]
    expect_identical(dim(ld), c(nrow(y), as.integer(choose(p + d - 1L, d))))
    expect_true(all(ld[w == 0, ] == 0))
  }
  h <- 5e-5
  for (j in seq_len(p)) {
    plus <- minus <- eta
    plus[, j] <- plus[, j] + h
    minus[, j] <- minus[, j] - h
    a <- derivatives(y, plus, w, family, order = 2L)
    b <- derivatives(y, minus, w, family, order = 2L)
    info <- paste(p, "predictors, column", j)
    expect_reference_equal(z$l1[, j], w * (a$l0 - b$l0) / (2 * h),
                           tolerance = 1e-7, info = info)
    expect_reference_equal(z$l2[, tri$i2[j, ]], (a$l1 - b$l1) / (2 * h),
                           tolerance = 2e-7, info = info)
    expect_reference_equal(z$l3[, as.vector(tri$i3[j, , ])],
                           (a$l2 - b$l2)[, as.vector(tri$i2)] / (2 * h),
                           tolerance = 5e-7, info = info)
  }
}

y <- y[1:2, ]
w <- w[1:2]
pure <- multinomial_logistic_normal(2L, sigma = 0, rank = 2L, factor_nodes = 17L)
eta <- rbind(c(-0.3, 0.5, 0.45, -0.25, 0.35),
             c(0.4, -0.1, -0.3, 0.12, -0.5),
             c(0.1, 0.4, 0.38, 0.15, 0.2))
check_differences(rbind(y, c(0, 1, 0)), eta, c(w, 0), pure)

# The reference and anchor share a dispersion group. Use a single row to
# exercise the case where dropping an array dimension can change indexing.
grouped <- multinomial_logistic_normal(4L, refcat = 3L, rank = 2L,
  dispersion = c(2L, 1L, 2L, 2L, 1L), anchors = c(4L, 2L),
  nodes = 15L, factor_nodes = 13L)
link <- c(-0.2, 0.4, 0.7, -0.3, log(0.45), log(0.3),
          0.2, -0.15, 0.3, 0.12, -0.08, 0.24, 0.22)
check_differences(rbind(c(0, 2, 3, 2, 1)), rbind(link), 1.25, grouped)

# With no second loadings the corresponding factor keeps its standard
# normal prior. All derivatives in the old coordinates match rank one.
eta <- eta[1:2, ]
eta[, 5L] <- 0
one <- multinomial_logistic_normal(2L, sigma = 0, rank = 1L, factor_nodes = 17L)
first <- derivatives(y, eta[, 1:4], w, one, order = 3L)
both <- derivatives(y, eta, w, pure, order = 3L)
moments <- factor_derivatives(y, eta, w, pure, 0L, scores = TRUE)$scores
expect_true(max(abs(moments$mean[, 2L])) < 1e-10)
expect_true(max(abs(moments$covariance[, 2L, 2L] - 1)) < 1e-10)
expect_true(max(abs(moments$covariance[, 1L, 2L])) < 1e-10)
expect_reference_equal(both$l0, first$l0, tolerance = 1e-8)
expect_reference_equal(both$l1[, 1:4], first$l1, tolerance = 1e-7)
for (k in 2:3) {
  key <- paste0("l", k)
  idx <- if (k == 2L) pure$tri$i2[1:4, 1:4] else pure$tri$i3[1:4, 1:4, 1:4]
  expect_reference_equal(both[[key]][, sort(unique(as.vector(idx)))], first[[key]],
                         tolerance = 1e-6)
}

# Removing both factors recovers the multinomial including its constant.
eta[, 3:5] <- 0
zero <- derivatives(y, eta, w, pure, order = 1L)
ll <- vapply(1:2, function(i) {
  dmultinom(y[i, ], prob = exp(c(0, eta[i, 1:2])), log = TRUE)
}, numeric(1L))
expect_reference_equal(zero$l0, ll, tolerance = 1e-10)
expect_true(max(abs(zero$l1[, 3:5])) < 1e-10)
