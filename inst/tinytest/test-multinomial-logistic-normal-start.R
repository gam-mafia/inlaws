factor_start <- getFromNamespace(".mln_factor_start", "inlaws")

# The mean trend is much stronger than the factor and orthogonal to it.
# Both a smooth mean fit and known offsets should leave the factor behind.
set.seed(871)
n <- 180L
x <- seq(0, 1, length.out = n)
direction <- seq(-0.55, 0.55, length.out = 5)
trend <- 2.5 * outer(sin(2 * pi * x), c(1, -1, 0, -1, 1))
logits <- trend + outer(rnorm(n), direction) + matrix(rnorm(n * 5, sd = 0.15), n)
y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1L, 65L, exp(logits[i, ])))
}, integer(5L)))
w <- rep(c(0, 1.5, 1), n / 3)
dat <- data.frame(x = x, w = w)
dat$y <- y
alignment <- function(b) abs(cor(c(b[1:2], 0, b[3:4]), direction))
offsets <- lapply(c(1L, 2L, 4L, 5L), function(j) trend[, j])
for (f in list(multinomial_logistic_normal(4, refcat = 3, rank = 1),
               multinomial_logistic_normal(4, refcat = 3, rank = 1,
                                           dispersion = c(2, 1, 2, 1, 2)),
               multinomial_logistic_normal(4, refcat = 3, rank = 1,
                                           dispersion = "category"),
               multinomial_logistic_normal(4, sigma = 0, refcat = 3, rank = 1))) {
  form <- multinomial_logistic_normal_formula(y ~ s(x, k = 6), f)
  G <- gam(form, family = f, data = dat, weights = w, method = "REML", fit = FALSE)
  E <- matrix(0, length(G$S), ncol(G$X))
  E[cbind(seq_along(G$off), G$off)] <- 1
  b <- factor_start(y, w, f, G$X, G$offset, E)
  raw <- factor_start(y, w, f)
  off <- factor_start(y, w, f, offset = offsets)
  expect_true(alignment(b) > 0.9)
  expect_true(alignment(off) > 0.9)
  expect_true(alignment(raw) < 0.3)
  expect_identical(b, factor_start(y, w, f, G$X, G$offset, E))
  # Altering zero-weight observations must not change the result.
  other <- y
  other[w == 0, ] <- 0
  other[w == 0, 1L] <- 1000
  expect_identical(b, factor_start(other, w, f, G$X, G$offset, E))
}

# The binary logit derivative at p=1/2 is 4. Remove counting noise
# from the variance of the proportions, then remove both logit variances.
y <- rbind(c(40, 60), c(60, 40))
f <- multinomial_logistic_normal(1, sigma = c(0.1, 0.2), rank = 1)
expected <- sqrt(16 * (0.1^2 - 0.4 * 0.6 / 99) - 0.1^2 - 0.2^2)
expect_equal(factor_start(y, NULL, f), expected, tolerance = 1e-12)

# Identical compositions offer no residual direction. A nonzero start
# still lets the optimiser move away from the zero-loading stationary point.
flat <- matrix(4, nrow = 8, ncol = 3)
f <- multinomial_logistic_normal(2, rank = 1)
seed <- .Random.seed
b <- factor_start(flat, NULL, f)
expect_true(all(is.finite(b)) && max(abs(b)) > 0)
expect_identical(b, factor_start(flat, NULL, f))
expect_identical(.Random.seed, seed)
