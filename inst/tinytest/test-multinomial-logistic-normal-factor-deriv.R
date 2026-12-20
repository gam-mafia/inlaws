source("helpers.R", local = TRUE)
derivatives <- getFromNamespace(".mln_deriv", "inlaws")

# For two categories the difference of the Gaussian perturbations has
# variance b^2 + sum(sigma^2). This also covers a pure factor with large
# totals and a narrow conditional likelihood.
y <- rbind(c(0, 8), c(3, 10), c(550, 450))
eta <- cbind(c(0.1, 0.6, -0.2), c(0.65, -0.9, 0.85))
w <- c(1, 0.5, 2)
for (s in list(c(0, 0), c(0.4, 0.3))) {
  # The kth mean derivative of the mass is the integral weighted by
  # He_k(z) / scale^k. Differentiating with respect to the loading b
  # instead gives b times the second derivative in the mean.
  target <- t(vapply(seq_len(nrow(y)), function(i) {
    b <- eta[i, 2L]
    scale <- sqrt(sum(s^2) + b^2)
    D <- vapply(0:6, function(k) {
      integrate(function(x) {
        p <- plogis(eta[i, 1L] + scale * x)
        H <- switch(k + 1L, 1, x, x^2 - 1, x^3 - 3 * x,
                    x^4 - 6 * x^2 + 3, x^5 - 10 * x^3 + 15 * x,
                    x^6 - 15 * x^4 + 45 * x^2 - 15)
        H * dbinom(y[i, 2L], sum(y[i, ]), p) * dnorm(x)
      }, -10, 10, rel.tol = 1e-10, abs.tol = 1e-14)$value / scale^k
    }, numeric(1L))
    d <- D[-1L] / D[1L]
    score <- c(d[1L], b * d[2L])
    h <- c(d[2L], b * d[3L], d[2L] + b^2 * d[4L])
    third <- c(d[3L], b * d[4L], d[3L] + b^2 * d[5L],
               3 * b * d[4L] + b^3 * d[6L])
    a <- score[1L]
    r <- score[2L]
    c(log(D[1L]), score, h - c(a^2, a * r, r^2),
      third - c(3 * a * h[1L], r * h[1L] + 2 * a * h[2L],
                a * h[3L] + 2 * r * h[2L], 3 * r * h[3L]) +
        2 * c(a^3, a^2 * r, a * r^2, r^3))
  }, numeric(10L)))
  family <- multinomial_logistic_normal(1L, sigma = s, rank = 1L,
                                        nodes = 25L, factor_nodes = 31L)
  z <- derivatives(y, eta, w, family, order = 3L)
  expect_reference_equal(z$l0, target[, 1L], tolerance = 1e-7)
  expect_reference_equal(z$l, sum(w * target[, 1L]), tolerance = 1e-7)
  expect_reference_equal(z$l1, w * target[, 2:3], tolerance = 1e-8)
  expect_reference_equal(z$l2, w * target[, 4:6], tolerance = 1e-8)
  expect_reference_equal(z$l3, w * target[, 7:10], tolerance = 1e-7)

  default <- multinomial_logistic_normal(1L, sigma = s, rank = 1L)
  z <- derivatives(y, eta, w, default, order = 3L)
  expect_reference_equal(z$l0, target[, 1L], tolerance = 1e-7)
  expect_reference_equal(z$l3, w * target[, 7:10], tolerance = 1e-5)
}

# Integrate the two log-ratio errors directly under the joint covariance.
# Given an error e, q = V^-1 e is the complete Gaussian mean score.
# Differentiating V = A diag(s^2) A' + b b' gives the loading score
# (q q' - V^-1) b. Average both scores over the conditional posterior.
axis <- seq(-8, 8, by = 0.1)
grid <- as.matrix(expand.grid(axis, axis))
mass <- as.vector(outer(dnorm(axis), dnorm(axis))) * 0.1^2
y <- rbind(c(0, 4, 8), c(7, 10, 3), c(5, 0, 2))
mu <- rbind(c(0, -0.2, 1), c(0, 0.8, -0.6), c(0, -1.5, -0.8))
loading <- rbind(c(0.3, -0.3, 0.1), c(-0.2, 0.3, 0.45), c(0.5, 0.2, -0.2))
w <- c(0.4, 2, 1)
s <- c(0.55, 0.3, 0.7)
for (ref in 1:3) {
  A <- diag(3L)[-ref, ]
  A[, ref] <- -1
  eta <- cbind(mu %*% t(A), loading %*% t(A))
  target <- t(vapply(seq_len(nrow(y)), function(i) {
    b <- eta[i, 3:4]
    V <- A %*% diag(s^2) %*% t(A) + outer(b, b)
    e <- grid %*% chol(V)
    rate <- exp(sweep(e, 2L, eta[i, 1:2], "+"))
    total <- sum(y[i, ])
    p <- dbinom(y[i, ref], total, 1 / (1 + rowSums(rate))) *
      dbinom(y[i, -ref][1L], total - y[i, ref], rate[, 1L] / rowSums(rate))
    value <- sum(p * mass)
    posterior <- p * mass / value
    q <- e %*% solve(V)
    U <- crossprod(q, posterior * q) - solve(V)
    c(log(value), colSums(posterior * q), U %*% b)
  }, numeric(5L)))
  family <- multinomial_logistic_normal(2L, sigma = s, refcat = ref, rank = 1L,
                                        nodes = 25L, factor_nodes = 25L)
  z <- derivatives(y, eta, w, family, order = 1L)
  expect_reference_equal(z$l0, target[, 1L], tolerance = 1e-8)
  expect_reference_equal(z$l1, w * target[, -1L], tolerance = 1e-7)
  if (ref == 1L) baseline <- z$l0
  expect_reference_equal(z$l0, baseline, tolerance = 1e-8)
}

# Flipping every loading in a row cannot change its marginal mass.
# Check every packed partial derivative, including mixed mean, log SD
# and loading terms, against a difference of the preceding order.
check_differences <- function(y, eta, w, family) {
  q <- ncol(eta)
  tri <- mgcv::trind.generator(q, reverse = FALSE)
  z <- derivatives(y, eta, w, family, order = 3L)
  direction <- c(rep(1, q - family$K), rep(-1, family$K))
  flipped <- derivatives(y, sweep(eta, 2L, direction, "*"), w, family, order = 1L)
  expect_reference_equal(flipped$l0, z$l0, tolerance = 1e-10)
  expect_reference_equal(flipped$l1, sweep(z$l1, 2L, direction, "*"),
                         tolerance = 1e-10)
  for (d in 1:3) {
    ld <- z[[paste0("l", d)]]
    expect_identical(dim(ld), c(nrow(y), as.integer(choose(q + d - 1L, d))))
    expect_true(all(ld[w == 0, ] == 0))
  }
  h <- 5e-5
  for (j in seq_len(q)) {
    plus <- minus <- eta
    plus[, j] <- plus[, j] + h
    minus[, j] <- minus[, j] - h
    a <- derivatives(y, plus, w, family, order = 2L)
    r <- derivatives(y, minus, w, family, order = 2L)
    info <- paste(q, "predictors, column", j)
    expect_reference_equal(z$l1[, j], w * (a$l0 - r$l0) / (2 * h),
                           tolerance = 1e-7, info = info)
    expect_reference_equal(z$l2[, tri$i2[j, ]], (a$l1 - r$l1) / (2 * h),
                           tolerance = 1e-7, info = info)
    expect_reference_equal(z$l3[, as.vector(tri$i3[j, , ])],
                           (a$l2 - r$l2)[, as.vector(tri$i2)] / (2 * h),
                           tolerance = 2e-7, info = info)
  }
}

y <- rbind(y, c(0, 0, 5))
w <- c(w, 0)
means <- rbind(mu[, -2L] - mu[, 2L], c(0.2, 0.1))
b <- rbind(loading[, -2L] - loading[, 2L], c(0.3, -0.5))
common <- multinomial_logistic_normal(2L, refcat = 2L, rank = 1L,
                                      nodes = 21L, factor_nodes = 25L)
pure <- multinomial_logistic_normal(2L, sigma = 0, refcat = 2L, rank = 1L,
                                    factor_nodes = 25L)
check_differences(y, cbind(means, log(c(0.45, 0.6, 0.35, 0.55)), b), w, common)
check_differences(y, cbind(means, b), w, pure)

# The reference can share an estimated SD with another category.
grouped <- multinomial_logistic_normal(3L, refcat = 3L, rank = 1L,
                                       dispersion = c(2L, 1L, 2L, 1L),
                                       nodes = 19L, factor_nodes = 21L)
eta <- cbind(means, -0.3, log(0.4), log(0.6), b, c(0.1, -0.2, 0.4, 0.1))
check_differences(cbind(y, c(2, 7, 0, 3)), eta, w, grouped)

# At zero loadings a pure factor is an ordinary multinomial. Loading
# scores vanish but the loading Hessian includes the outer product of
# the multinomial score as well as its curvature.
tri <- mgcv::trind.generator(4L, reverse = FALSE)
zero <- derivatives(y, cbind(means, b * 0), w, pure, order = 2L)
p <- exp(cbind(means[, 1L], 0, means[, 2L]))
p <- p / rowSums(p)
ll <- vapply(seq_len(nrow(y)), function(i) {
  dmultinom(y[i, ], prob = p[i, ], log = TRUE)
}, numeric(1L))
expect_reference_equal(zero$l, sum(w * ll), tolerance = 1e-10)
expect_true(max(abs(zero$l1[, 3:4])) < 1e-10)
score <- y[, -2L] - rowSums(y) * p[, -2L]
H <- zero$l2[, as.vector(tri$i2[1:2, 1:2])]
products <- score[, c(1L, 2L, 1L, 2L)] * score[, c(1L, 1L, 2L, 2L)]
expect_reference_equal(zero$l2[, as.vector(tri$i2[3:4, 3:4])], H + w * products,
                       tolerance = 1e-9)
