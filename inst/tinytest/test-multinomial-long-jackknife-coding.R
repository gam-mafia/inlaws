source("helpers.R", local = TRUE)

# Give the second category extra variation, so a change of units can
# dominate the trace ratio used by the direct jackknife correction.
set.seed(100)
n <- 180L
x <- runif(n)
p <- exp(cbind(0, rnorm(n, 0, 2.4), sin(2 * pi * x)))
Y <- vapply(seq_len(n), function(i) drop(rmultinom(1, 100, p[i, ])), integer(3L))
d <- data.frame(id = rep(seq_len(n), each = 3), taxon = factor(rep(1:3, n)),
                x = rep(x, each = 3), y = c(Y), b = rep(c(0, 1, 0), n),
                cc = rep(c(0, 0, 1), n))

refit <- function(data) {
  gam(y ~ b + cc + s(x, by = cc, k = 6, bs = "cr", pc = 0.5),
      family = multinomial_long(data$id, data$taxon), data = data,
      sp = 1000, method = "NCV",
      nei = long_nei(data$id, data$taxon, jackknife = TRUE))
}
m1 <- refit(d)
m2 <- refit(transform(d, b = b / 100))
m3 <- refit(transform(d, taxon = relevel(taxon, "2"), b = as.numeric(taxon == "1")))

# Map each covariance to the same probability contrasts. The data rows
# still refer to categories 1, 2, 3 in that order under every coding.
contrast_se <- function(m, V) {
  p <- predict_multinomial_long(m)
  X <- model.matrix(m)
  D <- p * (X - rowsum(p * X, d$id)[d$id, ])
  a <- which(d$taxon == "1")
  C <- rbind(D[a + 1L, ] - D[a, ], D[a + 2L, ] - D[a, ])
  sqrt(rowSums((C %*% V) * C))
}

raw <- long_jackknife_covariance(m1)
expect_identical(dimnames(raw), list(names(coef(m1)), names(coef(m1))))
expect_max_error(raw, t(raw), 1e-12)
units <- c(100, rep(1, length(coef(m1)) - 1L))
expect_max_error(long_jackknife_covariance(m2), raw * tcrossprod(units), 1e-9)
for (m in list(m2, m3)) {
  V <- long_jackknife_covariance(m)
  expect_max_error(predict_multinomial_long(m), predict_multinomial_long(m1), 1e-9)
  expect_max_error(contrast_se(m, V), contrast_se(m1, raw), 1e-8)
  # Preserve the existing mgcv convention, including its dependence on
  # coefficient units. These empirical deletion matrices have full rank.
  multiplier <- sum(diag(V)) / sum(diag(m$Ve))
  expect_numeric_equal(attr(m$Ve, "inv.learn"), multiplier, 1e-9)
  expect_max_error(vcov(m), V + multiplier * (attr(m$Ve, "Vp") - m$Ve), 1e-9)
  expect_true(max(abs(contrast_se(m, vcov(m)) - contrast_se(m1, vcov(m1)))) > 1e-5)
}

# Only one direction varies across these samples. The raw covariance
# keeps the null direction before mgcv puts a floor on the eigenvalues.
s <- data.frame(id = rep(1:10, each = 3), taxon = factor(rep(letters[1:3], 10)),
                y = c(rbind(1:10, 11:2, rep(6, 10))))
single <- gam(y ~ taxon, family = multinomial_long(s$id, s$taxon),
              data = s, method = "NCV", nei = long_nei(s$id, s$taxon, jackknife = TRUE))
ev <- eigen(long_jackknife_covariance(single), symmetric = TRUE)$values
expect_true(abs(ev[2]) < 5 * .Machine$double.eps * ev[1])

# Avoid regularising this null direction on the coefficient scale.
singular <- gam(y ~ taxon, family = multinomial_long(s$id, s$taxon), data = s,
                method = "NCV", nei = long_nei(s$id, s$taxon, jackknife = TRUE,
                                                jackknife_scale = "probability"))
expect_max_error(vcov(singular), long_jackknife_covariance(single), 1e-15)
expect_true(abs(eigen(vcov(singular), symmetric = TRUE)$values[2]) < 1e-15)

# Older objects did not retain the unadjusted matrix. Its null space
# cannot be reconstructed by subtracting the bias correction.
m1$long.jackknife <- NULL
expect_error(long_jackknife_covariance(m1), "Refit")
expect_error(long_jackknife_covariance(lm(y ~ b, data = d)), "multinomial_long")
