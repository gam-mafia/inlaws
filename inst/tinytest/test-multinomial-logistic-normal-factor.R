source("helpers.R", local = TRUE)
source("helpers-ncv-neighbourhoods.R", local = TRUE)

# One shared score in each sample and no independent logit errors.
set.seed(431)
n <- 75L
d <- data.frame(x = runif(n), z = runif(n, -1, 1))
b <- c(0.8, 0, -0.7, 0.3)
mu <- cbind(sin(6 * d$x), 0, 0.6 * d$z, -0.3)
rates <- exp(mu + outer(rnorm(n), b))
N <- sample(14:29, n, replace = TRUE)
d$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1, N[i], rates[i, ]))
}, integer(4L)))
colnames(d$y) <- c("a", "b", "c", "d")
d$w <- rep(c(0.7, 1, 1.3), 25L)
f <- multinomial_logistic_normal(3, sigma = 0, refcat = "b", rank = 1)
form <- multinomial_logistic_normal_formula(y ~ 1, f)
form[[1L]] <- y ~ s(x, k = 5)
form[[2L]] <- ~ z
expect_length(form, 6L)
expect_true(all(vapply(form[4:6], function(x) identical(x[[2]], 1), TRUE)))

# Independent normal grid for the full mass of a count vector. The
# held-out predictors include the loading estimates after deletion.
joint <- function(lp, y) {
  grid <- seq(-9, 9, by = 1 / 32)
  N <- rowSums(y)
  fixed <- lgamma(1 + N) - rowSums(lgamma(y + 1))
  fixed + vapply(seq_len(nrow(y)), function(i) {
    e <- sweep(outer(grid, lp[i, 4:6]), 2L, lp[i, 1:3], "+")
    l <- drop(e %*% y[i, -2L]) - N[i] * log1p(rowSums(exp(e)))
    log(sum(dnorm(grid) * exp(l)) / 32)
  }, numeric(1L))
}

nei <- grouped_neighbours(n)
for (m in c("REML", "efs", "NCV", "QNCV")) {
  if (m == "efs") {
    fit <- gam(form, family = f, data = d, weights = w, method = "REML", optimizer = "efs")
  } else if (m == "REML") {
    fit <- gam(form, family = f, data = d, weights = w, method = m)
  } else {
    fit <- gam(form, family = f, data = d, weights = w, method = m, nei = nei)
  }
  ncv <- m %in% c("NCV", "QNCV")
  check_neighbourhood_fit(fit, if (ncv) m else "REML", m, ncv)
  expect_true(deviance(fit) < fit$null.deviance)
  lp <- predict(fit, type = "link")
  expect_numeric_equal(lp, fitted(fit), tolerance = 1e-8)
  est <- multinomial_logistic_normal_loadings(fit)
  expect_identical(names(est), colnames(d$y))
  expect_true(est[2L] == 0 && abs(cor(est, b)) > 0.97)
  expect_numeric_equal(est[-2L], lp[1L, 4:6], tolerance = 1e-8)
  expect_numeric_equal(multinomial_logistic_normal_loadings(fit, "d"), est - est[4L],
                       tolerance = 1e-9)
  v <- multinomial_logistic_normal_covariance(fit, d[1:3, ], refcat = "d")
  expect_numeric_equal(v[2L, , ], tcrossprod(est[-4L] - est[4L]), tolerance = 1e-8)
  score <- multinomial_logistic_normal_log_mass(fit, d$y)
  expect_reference_equal(score, joint(lp, d$y), tolerance = 1e-6)
  expect_numeric_equal(logLik(fit), sum(score * d$w), tolerance = 1e-7)
  expect_numeric_equal(sum(residuals(fit)^2), deviance(fit), tolerance = 1e-7)

  if (!ncv) next
  rows <- nei$d
  held <- attr(fit$NCV, "eta.cv")
  full <- lp[rows, , drop = FALSE]
  expect_true(max(abs(held[, 4:6] - full[, 4:6])) > 1e-3)
  criterion <- function(x) sum(d$w[rows] * joint(x, d$y[rows, ]))
  if (m == "NCV") {
    target <- criterion(held)
  } else {
    h <- 0.002
    left <- criterion(full - h * (held - full))
    right <- criterion(full + h * (held - full))
    mid <- criterion(full)
    target <- mid + (right - left) / (2 * h) + (left + right - 2 * mid) / (2 * h^2)
  }
  expect_numeric_equal(fit$NCV, -target, tolerance = 1e-6)
}

# Standard normal posterior moments from direct integration. Positive
# prior weights do not raise the conditional multinomial mass to a power.
scores <- multinomial_logistic_normal_scores(fit)
expect_identical(dim(scores), c(n, 2L))
for (i in 1:3) {
  kernel <- function(u) {
    vapply(u, function(x) {
      logits <- numeric(4L)
      logits[-2L] <- lp[i, 1:3] + x * lp[i, 4:6]
      dnorm(x) * dmultinom(d$y[i, ], prob = exp(logits))
    }, numeric(1L))
  }
  mom <- vapply(0:2, function(j) integrate(function(u) u^j * kernel(u), -9, 9,
                                          abs.tol = 1e-14)$value, numeric(1L))
  mom <- mom / mom[1L]
  expect_reference_equal(scores[i, ], c(mom[2L], sqrt(mom[3L] - mom[2L]^2)),
                         tolerance = 1e-5)
}

# Estimate a common independent SD alongside all three loadings and a
# smoothing parameter. The resulting covariance includes both components.
set.seed(373)
n <- 64L
sites <- data.frame(x = runif(n))
b <- c(0.70, -0.60, 0.23)
z <- rnorm(n)
mu <- cbind(0, sin(2 * pi * sites$x), 0.4 - 0.8 * sites$x, -0.2)
rates <- exp(mu + cbind(0, outer(z, b)) + matrix(rnorm(4 * n, sd = 0.36), n, 4))
sites$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1, sample(18:38, 1), rates[i, ]))
}, integer(4L)))
mixed <- multinomial_logistic_normal(3, rank = 1, nodes = 11L, factor_nodes = 9L)
forms <- multinomial_logistic_normal_formula(y ~ 1, mixed)
forms[[1L]] <- y ~ s(x, k = 5)
forms[[2L]] <- ~ x
expect_length(forms, 7L)
g <- gam(forms, data = sites, family = mixed, method = "REML", optimizer = "efs")
check_neighbourhood_fit(g, "REML", "estimated SD", ncv = FALSE)
sd <- exp(fitted(g)[1L, 4L])
loading <- multinomial_logistic_normal_loadings(g)
expect_true(abs(sd - 0.36) < 0.12 && abs(cor(loading[-1L], b)) > 0.95)
v <- multinomial_logistic_normal_covariance(g, sites[1, , drop = FALSE])
expect_numeric_equal(v, (diag(3) + 1) * sd^2 + tcrossprod(loading[-1L]), tolerance = 1e-8)
rows <- c(2L, 7L, 1L)
nd <- sites[rows, ]
pred <- predict(g, newdata = nd, type = "response", se.fit = TRUE)
expect_true(all(is.finite(pred$se.fit) & pred$se.fit > 0))
expect_true(max(abs(rowSums(pred$fit) - 1)) < 1e-10)
draw <- grouped_response_draws(g, rbind(coef(g), coef(g)), newdata = nd, totals = 20:22)
expect_true(all(apply(draw, c(1L, 3L), sum) == rep(20:22, 2L)))
expect_numeric_equal(multinomial_logistic_normal_log_mass(g, nd$y, nd),
                     multinomial_logistic_normal_log_mass(g, sites$y)[rows], tolerance = 1e-8)

# Some eigensolvers give zero weight to the outermost Hermite nodes.
# Index the retained product grid even at the largest requested order.
for (r in 1:2) {
  high <- multinomial_logistic_normal(2L, rank = r, sigma = 0, factor_nodes = 80L)
  eta <- matrix(0.1, 1L, high$nlp)
  mass <- high$ll(rbind(c(1, 2, 3)), NULL, NULL, NULL, high, eta = eta)$l
  high$factor_nodes <- 21L
  low <- high$ll(rbind(c(1, 2, 3)), NULL, NULL, NULL, high, eta = eta)$l
  expect_max_error(mass, low, 1e-10)
}
expect_error(multinomial_logistic_normal(6, rank = 6L), "rank")
expect_error(multinomial_logistic_normal(3, rank = -1L), "rank")
expect_error(multinomial_logistic_normal(3, rank = 1, factor_nodes = 4L), "factor_nodes")
expect_error(multinomial_logistic_normal(1, rank = 1), "Too many")
expect_error(multinomial_logistic_normal(3, rank = 1, dispersion = "category"), "Too many")
expect_error(multinomial_logistic_normal_loadings(g, "absent"), "refcat")
expect_error(multinomial_logistic_normal_loadings(list()), "rank")
bad <- forms
bad[[6L]] <- ~ x
expect_error(gam(bad, family = mixed, data = sites, method = "REML"), "loading")
bad[[6L]] <- ~ 1 + offset(x)
expect_error(gam(bad, family = mixed, data = sites, method = "REML"), "loading")
bad <- d
bad$y <- diag(4)[rep(1:4, length.out = nrow(d)), ]
expect_error(gam(form, family = f, data = bad, method = "REML"), "totals")
