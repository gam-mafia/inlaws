# Estimate independent dispersion alongside the two factors, with manual
# anchor categories and non-unit prior weights.
set.seed(9231)
n <- 72L
d <- data.frame(x = runif(n), z = runif(n, -1, 1))
B <- cbind(c(-0.2, 0.65, -0.48, 0.25, 0), c(0.13, -0.2, 0.48, 0.6, 0))
mu <- cbind(sin(6 * d$x), -0.1, 0.3 * d$z, 0.1, 0)
U <- matrix(rnorm(n * 2L), n)
logits <- mu + tcrossprod(U, B) + matrix(rnorm(n * 5, sd = 0.32), n, 5)
N <- sample(24:46, n, replace = TRUE)
d$w <- rep(1, n)
d$w[c(2L, 6L)] <- 0
d$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1, N[i], exp(logits[i, ])))
}, integer(5L)))
colnames(d$y) <- letters[1:5]
f <- multinomial_logistic_normal(4, rank = 2, nodes = 11, refcat = "e",
                                   anchors = c("b", "d"))
form <- multinomial_logistic_normal_formula(y ~ 1, f)
form[[1L]] <- y ~ s(x, k = 5)
form[[3L]] <- ~ z

fit <- gam(form, data = d, family = f, weights = w, method = "REML", optimizer = "efs")
expect_identical(fit$outer.info$conv, "full convergence")
expect_identical(fit$family$anchor.categories, c("b", "d"))
expect_true(abs(exp(fitted(fit)[1, 5]) - 0.32) < 0.08)
est <- multinomial_logistic_normal_loadings(fit, rotation = "procrustes", target = B)
expect_true(cor(c(est), c(B)) > 0.9)
a <- multinomial_logistic_normal_loadings(fit)
expect_true(a[2L, 2L] == 0 && a[2L, 1L] > 0 && a[4L, 2L] > 0)
nd <- d[c(5, 1), ]
v <- multinomial_logistic_normal_covariance(fit, nd)
expected <- tcrossprod(a[-5L, ]) + (diag(4) + 1) * exp(2 * fitted(fit)[1, 5])
expect_true(max(abs(v[1, , ] - expected)) < 1e-8)
p <- predict(fit, newdata = nd, type = "response", se.fit = TRUE)
expect_true(all(is.finite(p$se.fit) & p$se.fit > 0))
expect_true(max(abs(rowSums(p$fit) - 1)) < 1e-9)
draw <- grouped_response_draws(fit, rbind(coef(fit), coef(fit)), newdata = nd, totals = 20:21)
expect_true(all(apply(draw, c(1L, 3L), sum) == rep(20:21, 2L)))
if (requireNamespace("gratia", quietly = TRUE) && utils::packageVersion("gratia") >= "0.12.1") {
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 3)
  expect_true(all(is.finite(pit) & pit >= 0 & pit <= 1))
  plots <- gratia::appraise(fit, n_simulate = 2L, n_uniform = 2L, seed = 12)
  expect_inherits(plots, "patchwork")
}
