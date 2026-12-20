source("helpers.R", local = TRUE)
source("helpers-multinomial.R", local = TRUE)

# Differentiate along each predictor, including two distinct score directions.
# This checks the packing of repeated and mixed indices through order four.
transform_deriv <- getFromNamespace(".inlaws_loading_deriv", "inlaws")
deriv <- getFromNamespace(".multinomial_deriv", "inlaws")
L <- cbind(c(1, -0.5), c(-0.2, 0.8))
fam <- multinomial(2, loadings = L)
lp <- matrix(rnorm(20), nrow = 5)
y <- dat$y[1:5, ]
w <- c(0, 0.5, 1, 1, 2)
evaluate <- function(lp, order) {
  eta <- lp %*% t(cbind(diag(2), L))
  z <- deriv(y, eta, w, order)
  transform_deriv(z, L, fam$loading.plans, order)
}
z <- evaluate(lp, 4L)
h <- 1e-5
for (j in seq_len(ncol(lp))) {
  plus <- minus <- lp
  plus[, j] <- plus[, j] + h
  minus[, j] <- minus[, j] - h
  a <- evaluate(plus, 3L)
  b <- evaluate(minus, 3L)
  expect_max_error(z$l1[, j], w * (a$l0 - b$l0) / (2 * h), 1e-7)
  for (r in 2:4) {
    low <- paste0("l", r - 1L)
    high <- paste0("l", r)
    # Take the first occurrence of each distinct packed lower-order index.
    before <- if (r == 2L) seq_len(ncol(lp)) else fam$tri[[paste0("i", r - 1L)]]
    after <- matrix(fam$tri[[paste0("i", r)]], ncol = ncol(lp))
    ix <- after[match(seq_len(ncol(a[[low]])), as.vector(before)), j]
    expect_max_error(z[[high]][, ix], (a[[low]] - b[[low]]) / (2 * h), 1e-7)
  }
}

# Include offsets on a direct predictor and on the score. Compare fitted
# probabilities and standard errors with the predictors and full covariance.
L <- matrix(c(1, -0.5), ncol = 1L)
map <- function(lp) cbind(lp[, 1] + lp[, 3], lp[, 2] - lp[, 3] / 2)
form <- list(y ~ 1 + offset(o), ~ 1, ~ 0 + s(x, k = 5) + offset(-o / 2))
fit <- gam(form, data = dat, weights = w, family = multinomial(2, L), method = "REML")
expect_true(fit$outer.info$conv == "full convergence")
lp <- predict(fit, type = "link")
expect_identical(dim(lp), c(n, 3L))
expect_numeric_equal(fitted(fit), lp, 1e-8)
p <- probabilities(map(lp))
expect_numeric_equal(predict(fit, type = "response"), p, 1e-8)
expect_numeric_equal(logLik(fit), sum(dat$w * log_mass(dat$y, p)), 1e-8)
expect_numeric_equal(residuals(fit, type = "response"), dat$y - total * p, 1e-8)
expect_numeric_equal(sum(residuals(fit)^2), deviance(fit), 1e-8)
null <- gam(list(y ~ 1 + offset(o / 2), ~ 1 + offset(o / 4)),
            family = multinomial(2), data = dat, weights = w, method = "REML")
expect_numeric_equal(fit$null.deviance, deviance(null), 1e-7)
nd <- dat[1:7, c("x", "o")]
pr <- predict(fit, nd, type = "response", se.fit = TRUE, block.size = 3)
expect_numeric_equal(pr$fit, p[1:7, ], 1e-8)
jac <- vapply(seq_along(coef(fit)), function(i) {
  plus <- minus <- fit
  plus$coefficients[i] <- plus$coefficients[i] + h
  minus$coefficients[i] <- minus$coefficients[i] - h
  pa <- probabilities(map(predict(plus, nd, type = "link")))
  pb <- probabilities(map(predict(minus, nd, type = "link")))
  as.vector((pa - pb) / (2 * h))
}, numeric(length(pr$fit)))
expect_max_error(pr$se.fit, sqrt(rowSums((jac %*% vcov(fit)) * jac)), 1e-7)
diag_fun <- fit$family$gratia_diagnostics
expect_numeric_equal(diag_fun(lp, dat$w, 1, dat$y, NULL)$mean, total * p, 1e-8)
expect_error(diag_fun(map(lp), dat$w, 1, dat$y, NULL), "direct predictors")
draws <- grouped_response_draws(fit, rbind(coef(fit)))
expect_numeric_equal(rowSums(draws[, , 1]), total, 1e-8)

# Check both criteria independently after transforming the held-out scores.
for (method in c("NCV", "QNCV")) {
  cv <- gam(form, data = dat, weights = w, family = multinomial(2, L),
            method = method, nei = nei)
  held <- map(attr(cv$NCV, "eta.cv"))
  counts <- dat$y[rows, ]
  if (method == "NCV") {
    score <- log_mass(counts, probabilities(held))
  } else {
    full <- map(predict(cv, type = "link")[rows, ])
    p0 <- probabilities(full)
    delta <- cbind(0, held - full)
    centered <- delta - rowSums(p0 * delta)
    score <- log_mass(counts, p0) + rowSums(counts * centered) -
      total[rows] * rowSums(p0 * centered^2) / 2
  }
  expect_numeric_equal(cv$NCV, -sum(dat$w[rows] * score), 1e-7, info = method)
}

# More coefficients than groups, with two scores and full-rank penalties.
small <- dat[1:24, ]
small$id <- factor(seq_len(nrow(small)))
L <- cbind(c(1, -0.5), c(-0.2, 0.8))
re <- gam(list(y ~ 1, ~ 1, ~ 0 + s(id, bs = "re"), ~ 0 + s(id, bs = "re")),
          family = multinomial(2, L), data = small, method = "REML",
          optimizer = c("outer", "bfgs"))
expect_true(re$outer.info$conv == "full convergence")
expect_length(coef(re), 2L + 2L * nrow(small))
expected <- probabilities(fitted(re) %*% t(cbind(diag(2), L)))
expect_numeric_equal(predict(re, type = "response"), expected, 1e-8)

# With a common penalty, an orthogonal change of basis within a score
# pair leaves its covariance unchanged. The separate smooth is held fixed.
rotate_fit <- function(U) {
  A <- cbind(c(0.7, -0.5), U)
  gam(list(y ~ 1, ~ 1, ~ 0 + s(x, k = 5, sp = 0.3),
           ~ 0 + s(id, bs = "re", sp = 2), ~ 0 + s(id, bs = "re", sp = 2)),
      family = multinomial(2, loadings = A), data = small, method = "REML")
}
U <- rbind(c(1, 0.4), c(-0.2, 0.7))
rotation <- rbind(c(0.6, -0.8), c(0.8, 0.6))
original <- rotate_fit(U)
rotated <- rotate_fit(U %*% rotation)
pr1 <- predict(original, type = "response", se.fit = TRUE)
pr2 <- predict(rotated, type = "response", se.fit = TRUE)
expect_numeric_equal(pr1$fit, pr2$fit, 1e-7)
expect_numeric_equal(pr1$se.fit, pr2$se.fit, 1e-7)
expect_numeric_equal(original$gcv.ubre, rotated$gcv.ubre, 1e-7)
expect_numeric_equal(fitted(original)[, 4:5] %*% rotation, fitted(rotated)[, 4:5], 1e-6)
expect_numeric_equal(fitted(original)[, 1:3], fitted(rotated)[, 1:3], 1e-6)
expect_numeric_equal(logLik(rotated), sum(log_mass(small$y, pr2$fit)), 1e-7)

expect_error(multinomial(2, c(1, 2)), "finite numeric matrix")
expect_error(multinomial(2, matrix(1, 3)), "K rows")
expect_error(multinomial(2, matrix(c(1, NA))), "finite numeric matrix")
expect_error(multinomial(2, matrix(0, 2)), "nonzero")
expect_error(gam(list(y ~ 1, ~ 1), family = multinomial(2, L), data = dat),
             "one formula per loading column|incorrect number of linear predictors")
expect_error(gam(list(y ~ 1, ~ 1, ~ x), family = multinomial(2, L[, 1, drop = FALSE]),
                 data = dat), "Score intercept")
