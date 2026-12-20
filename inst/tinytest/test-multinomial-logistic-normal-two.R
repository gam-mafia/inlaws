source("helpers.R", local = TRUE)
source("helpers-ncv-neighbourhoods.R", local = TRUE)

set.seed(9231)
n <- 72L
d <- data.frame(x = runif(n), z = runif(n, -1, 1))
B <- cbind(c(-0.2, 0.65, -0.48, 0.25, 0), c(0.13, -0.2, 0.48, 0.6, 0))
mu <- cbind(sin(6 * d$x), -0.1, 0.3 * d$z, 0.1, 0)
U <- matrix(rnorm(n * 2L), n)
logits <- mu + tcrossprod(U, B)
N <- sample(24:46, n, replace = TRUE)
d$w <- rep(1, n)
d$w[c(2L, 6L)] <- 0
d$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1, N[i], exp(logits[i, ])))
}, integer(5L)))
colnames(d$y) <- letters[1:5]
f <- multinomial_logistic_normal(4, sigma = 0, rank = 2, factor_nodes = 11, refcat = "e")
form <- multinomial_logistic_normal_formula(y ~ 1, f)
form[[1L]] <- y ~ s(x, k = 5)
form[[3L]] <- ~ z

expect_length(form, 11L)
expect_true(all(vapply(form[5:11], function(x) identical(x[[2]], 1), TRUE)))

# Delete complete samples in blocks. With quadratic NCV, check the criterion
# by finite differences of the integrated joint mass in the deletion direction.
for (method in c("REML", "NCV", "QNCV")) {
  ncv <- method != "REML"
  nei <- if (ncv) grouped_neighbours(n)
  fit <- gam(form, data = d, weights = w, family = f, method = method, nei = nei)
  check_neighbourhood_fit(fit, method, method, ncv)
  lp <- predict(fit, type = "link")
  expect_numeric_equal(lp, fitted(fit), tolerance = 1e-8)
  mass <- multinomial_logistic_normal_log_mass(fit, d$y)
  expect_numeric_equal(logLik(fit), sum(mass * d$w), tolerance = 1e-7)
  expect_true(deviance(fit) < fit$null.deviance)
  est <- multinomial_logistic_normal_loadings(fit, rotation = "procrustes", target = B)
  expect_true(cor(c(est), c(B)) > 0.94)
  if (!ncv) next
  rows <- nei$d
  held <- attr(fit$NCV, "eta.cv")
  full <- lp[rows, , drop = FALSE]
  expect_true(max(abs(held[, 5:11] - full[, 5:11])) > 1e-3)
  criterion <- function(x) {
    fit$family$ll(d$y[rows, ], NULL, NULL, d$w[rows], fit$family, eta = x)$l
  }
  if (method == "NCV") {
    target <- criterion(held)
  } else {
    h <- 0.001
    l <- criterion(full - h * (held - full))
    r <- criterion(full + h * (held - full))
    mid <- criterion(full)
    target <- mid + (r - l) / (2 * h) + (r + l - 2 * mid) / (2 * h^2)
  }
  expect_numeric_equal(fit$NCV, -target, tolerance = 1e-6)
}

# Estimated directions, their scores and conditional covariance must rotate
# together. The fitted contribution and all its uncertainties are invariant.
A <- multinomial_logistic_normal_loadings(fit)
pivots <- fit$family$anchor.categories
expect_identical(dim(A), c(5L, 2L))
expect_identical(rownames(A), colnames(d$y))
expect_true(A[pivots[1], 2] == 0 && all(diag(A[pivots, ]) > 0))
expect_true(all(A["e", ] == 0))
V <- multinomial_logistic_normal_covariance(fit, d[1, , drop = FALSE], refcat = "b")
rebased <- multinomial_logistic_normal_loadings(fit, "b")
expect_numeric_equal(rebased, sweep(A, 2, A["b", ], "-"), 1e-12)
expect_numeric_equal(V, tcrossprod(rebased[-2, ]), 1e-9)
s <- multinomial_logistic_normal_scores(fit)
expect_identical(dim(s$mean), c(n, 2L))
expect_identical(dim(s$covariance), c(n, 2L, 2L))
expect_true(all(is.na(s$mean[d$w == 0, ])))
expect_true(all(is.na(s$covariance[d$w == 0, , ])))
expect_true(all(s$sd[d$w > 0, ] > 0))
for (type in c("principal", "varimax", "procrustes", "raw")) {
  target <- if (type == "procrustes") B
  L <- multinomial_logistic_normal_loadings(fit, rotation = type, target = target)
  z <- multinomial_logistic_normal_scores(fit, rotation = type, target = target)
  expect_numeric_equal(tcrossprod(L), tcrossprod(A), 1e-9)
  expect_numeric_equal(tcrossprod(z$mean, L), tcrossprod(s$mean, A), 1e-9)
  if (type == "principal")
    expect_true(abs(crossprod(scale(L, scale = FALSE))[1, 2]) < 1e-9)
  if (type == "procrustes")
    expect_true(all(diag(cor(z$mean, U, use = "complete.obs")) > 0.75))
  for (i in c(1L, 3L)) {
    expect_numeric_equal(z$sd[i, ]^2, diag(z$covariance[i, , ]), 1e-9)
    expect_numeric_equal(L %*% z$covariance[i, , ] %*% t(L),
                         A %*% s$covariance[i, , ] %*% t(A), 1e-9)
  }
}
expect_error(multinomial_logistic_normal_scores(fit, "procrustes"), "target")
expect_error(multinomial_logistic_normal_loadings(fit, target = B), "target")
expect_error(multinomial_logistic_normal(1L, sigma = 0, rank = 2L), "rank")
expect_error(multinomial_logistic_normal(2L, rank = 2L), "Too many")
expect_error(multinomial_logistic_normal(4L, rank = 2L, dispersion = "category"), "Too many")
expect_error(multinomial_logistic_normal(4L, rank = 2L, anchors = c(2, 2)), "anchors")
expect_error(multinomial_logistic_normal(4L, rank = 2L, anchors = c(1, 3)), "reference")
expect_error(multinomial_logistic_normal(4L, rank = 1L, anchors = 3), "anchors")
bad <- multinomial_logistic_normal(4, sigma = 0, rank = 2, refcat = "e",
                                   anchors = c("b", "e"))
expect_error(gam(form, data = d, family = bad, method = "REML"), "reference")
bad <- form
bad[[11L]] <- ~ x
expect_error(gam(bad, data = d, family = f, method = "REML"), "loading")
