source("helpers.R", local = TRUE)
source("helpers-ncv-neighbourhoods.R", local = TRUE)

# Score entire count vectors independently by integrating on a regular
# grid of two correlated log ratios. Both ratios subtract category b.
step <- 1 / 8
axis <- seq(-8, 8, by = step)
grid <- as.matrix(expand.grid(axis, axis))
mass <- as.vector(outer(dnorm(axis), dnorm(axis))) * step^2
log_mass <- function(eta, y, group) {
  total <- rowSums(y)
  constant <- lgamma(1 + total) - rowSums(lgamma(1 + y))
  constant + vapply(seq_len(nrow(y)), function(i) {
    v <- exp(2 * eta[i, 2L + group])
    R <- chol(diag(v[-2L]) + v[2L])
    errors <- grid %*% R
    a_logit <- eta[i, 1L] + errors[, 1L]
    c_logit <- eta[i, 2L] + errors[, 2L]
    exponent <- y[i, 1L] * a_logit + y[i, 3L] * c_logit -
      total[i] * log1p(exp(a_logit) + exp(c_logit))
    log(sum(mass * exp(exponent)))
  }, numeric(1L))
}

# Each category has its own SD. The reference is in the middle, so the
# order of the SDs differs from the order of the two mean predictors.
set.seed(463)
n <- 120L
d <- data.frame(x = runif(n, -1, 1))
mu <- cbind(-0.2 + 0.9 * d$x, 0, 0.3 - 0.65 * d$x)
truth_sd <- c(0.35, 0.75, 0.55)
rates <- exp(mu + sweep(matrix(rnorm(n * 3L), n), 2L, truth_sd, "*"))
d$counts <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1L, 50L + i %% 35L, rates[i, ]))
}, integer(3L)))
colnames(d$counts) <- c("a", "b", "c")
family <- multinomial_logistic_normal(2, dispersion = "category", refcat = "b")
form <- multinomial_logistic_normal_formula(counts ~ x, family)
expect_length(form, 5L)
fit <- gam(form, family = family, data = d, method = "REML")
lp <- predict(fit, type = "link")
expect_identical(dim(lp), c(n, 5L))
expect_identical(fit$family$sd.group, 1:3)
estimate <- exp(lp[1L, 3:5])
expect_true(max(abs(estimate - truth_sd)) < 0.15)
expect_true(max(abs(lp[, 1:2] - mu[, -2L])) < 0.2)
score <- multinomial_logistic_normal_log_mass(fit, d$counts)
expect_reference_equal(score, log_mass(lp, d$counts, 1:3), tolerance = 1e-7)
expect_numeric_equal(logLik(fit), sum(score), tolerance = 1e-7)

# Holding those SDs fixed should reproduce the same conditional optimum
# for the mean coefficients, and hence the same marginal count masses.
fixed <- multinomial_logistic_normal(2, refcat = 2L, sigma = estimate)
refit <- gam(form[1:2], family = fixed, data = d, method = "REML")
expect_numeric_equal(predict(refit, type = "link"), lp[, 1:2], tolerance = 1e-5)
expect_reference_equal(multinomial_logistic_normal_log_mass(refit, d$counts),
                       score, tolerance = 1e-5)

# Express the same covariance in each additive log-ratio basis. Use an
# explicit contrast matrix so the reference's shared contribution is tested.
covariance <- multinomial_logistic_normal_covariance
for (ref in 1:3) {
  cats <- colnames(d$counts)
  C <- diag(3L)[-ref, ]
  C[, ref] <- -1
  expected <- C %*% diag(estimate^2) %*% t(C)
  result <- covariance(fit, d[3:1, ], refcat = cats[ref])
  expect_identical(dim(result), c(3L, 2L, 2L))
  expect_identical(dimnames(result)[[2L]], cats[-ref])
  expect_identical(dimnames(result)[[3L]], cats[-ref])
  expect_numeric_equal(result[1L, , ], expected, tolerance = 1e-10)
  expect_numeric_equal(covariance(refit, d[2, , drop = FALSE], refcat = ref),
                       expected, tolerance = 1e-10)
}
expect_numeric_equal(covariance(fit), covariance(fit, refcat = 2L), tolerance = 1e-10)
expect_error(covariance(fit, refcat = "other"), "refcat")
expect_error(covariance(fit, refcat = 4L), "refcat")
expect_error(covariance(fit, refcat = NA_integer_), "refcat")
expect_error(covariance(fit, refcat = 0), "refcat")

# The reference has its own constant SD. The remaining two categories
# share an SD which varies across samples, including the held-out rows.
set.seed(931)
n <- 60L
g <- data.frame(x = runif(n), z = runif(n, -1, 1), w = rep(c(0.7, 1.3, 1), n / 3L))
mu <- cbind(sin(2 * pi * g$x), 0, g$z * 0.6)
group <- c(2L, 1L, 2L)
sd_by_group <- cbind(0.7, 0.4 * exp(0.5 * g$z))
rates <- exp(mu + sd_by_group[, group] * matrix(rnorm(n * 3L), n))
g$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1L, 18L + i %% 17L, rates[i, ]))
}, integer(3L)))
family <- multinomial_logistic_normal(2, dispersion = group, refcat = 2L)
form <- multinomial_logistic_normal_formula(y ~ s(x, k = 4), family,
                                           scale = list(~ 1, ~ z))
form[[2L]] <- ~ z
expect_length(form, 4L)
expect_identical(family$sd.group, group)
nei <- grouped_neighbours(n)
rows <- nei$d
for (method in c("REML", "NCV", "QNCV")) {
  if (method == "REML") {
    fit <- gam(form, data = g, family = family, weights = w, method = method,
               optimizer = "efs")
  } else {
    fit <- gam(form, data = g, family = family, weights = w, method = method,
               nei = nei)
  }
  check_neighbourhood_fit(fit, method, method, ncv = method != "REML")
  lp <- predict(fit, type = "link")
  expect_identical(dim(lp), c(n, 4L))
  expect_true(sd(lp[, 3L]) < 1e-10 && sd(lp[, 4L]) > 0.05)
  v <- covariance(fit)
  expect_numeric_equal(v[, 1L, 2L], exp(2 * lp[, 3L]), tolerance = 1e-10)
  expect_numeric_equal(v[, 1L, 1L], exp(2 * lp[, 4L]) + exp(2 * lp[, 3L]),
                       tolerance = 1e-10)
  ll <- log_mass(lp, g$y, group)
  expect_numeric_equal(logLik(fit), sum(g$w * ll), tolerance = 1e-6, info = method)
  if (method == "REML") next

  # Reverse the order of the three rows in each deletion. For QNCV take
  # directional differences of the independently integrated log masses.
  held <- attr(fit$NCV, "eta.cv")
  full <- lp[rows, , drop = FALSE]
  expect_identical(dim(held), dim(full))
  expect_true(max(abs(held[, 3:4] - full[, 3:4])) > 1e-3)
  log_score <- function(x) sum(g$w[rows] * log_mass(x, g$y[rows, ], group))
  if (method == "NCV") {
    expected <- log_score(held)
  } else {
    h <- 0.002
    left <- log_score(full - h * (held - full))
    right <- log_score(full + h * (held - full))
    base <- log_score(full)
    expected <- base + (right - left) / (2 * h) + (left + right - 2 * base) / (2 * h^2)
  }
  expect_numeric_equal(fit$NCV, -expected, tolerance = 1e-6, info = method)
}

nd <- g[1:3, , drop = FALSE]
nd$z[2L] <- NA
v <- covariance(fit, nd)
expect_true(all(is.na(v[2L, , ])) && all(is.finite(v[c(1L, 3L), , ])))

# A binary response retains both covariance dimensions even with one row.
binary <- gam(cbind(a, b) ~ 1, data = as.data.frame(d$counts),
              family = multinomial_logistic_normal(sigma = c(0.3, 0.4)),
              method = "REML")
v <- covariance(binary, data.frame(x = 0))
expect_identical(dim(v), c(1L, 1L, 1L))
expect_numeric_equal(v, 0.25, tolerance = 1e-10)

# The only log ratio in a binary response identifies the sum of the two
# variances. It cannot identify two separate dispersion predictors.
expect_error(multinomial_logistic_normal(1, dispersion = "category"), "only one")
expect_error(multinomial_logistic_normal(1, dispersion = 1:2), "only one")
expect_identical(multinomial_logistic_normal(1, dispersion = c(1, 1))$n.sd, 1L)
expect_error(multinomial_logistic_normal(2, sigma = 0.5, dispersion = group),
             "fixed")

# Require a group for every category, no skipped numbers, and one
# one-sided formula per group when the scale effects differ.
for (bad in list("other", c(1, 2), c(1, 2, 0), c(1, 3, 1), c(1, NA, 2),
                 c(1, 1.5, 2), c(1, 2, Inf), matrix(1:3, 1L))) {
  expect_error(multinomial_logistic_normal(2, dispersion = bad), "dispersion")
}
for (bad in list(list(~ x), list(~ x, ~ z, ~ 1), list(~ x, y ~ z), y ~ z)) {
  expect_error(multinomial_logistic_normal_formula(y ~ x, family, scale = bad),
               "one-sided")
}
expect_error(gam(form[1:3], data = g, family = family, method = "REML"),
             "predictors|formula")

# Pool only distinct log SD intercepts. Keep fixed smoothing parameters
# in the original setup when adding a free or fixed pooling strength.
pool <- multinomial_logistic_normal_pool
expect_error(pool(fit), "fit = FALSE")
expect_error(pool(gam(list(y ~ x, ~ z, ~ 1), family = multinomial_logistic_normal(2),
                      data = g, fit = FALSE)), "at least two")
expect_error(pool(gam(form, family = family, data = g, fit = FALSE)), "intercept-only")
spec <- list(y ~ s(x, k = 4, sp = 0.4), ~ z, ~ 1, ~ 1)
setup <- gam(spec, family = family, data = g, fit = FALSE)
expect_error(pool(pool(setup)), "already")
for (bad in list(0, -1, NA_real_, Inf, c(0.1, 0.2), "free"))
  expect_error(pool(setup, sp = bad), "sp must")
for (bad in list(1, c(1, NA), c(1, Inf), 1:3, matrix(1:2)))
  expect_error(pool(setup, by = bad), "label")
expect_error(pool(setup, by = 1:2), "same pool")
pooled <- pool(setup, by = factor(c("A", "A")))
expect_length(setup$S, 1L)
expect_length(pooled$S, 2L)
expect_error(gam(G = pooled, method = "REML", optimizer = "efs"), "EFS requires")
free <- gam(G = pooled, method = "REML")
expect_true(free$sp[["sd.pool"]] > 0)
expect_numeric_equal(free$full.sp, c(0.4, free$sp[["sd.pool"]]), tolerance = 1e-10)
locked <- gam(G = pool(setup, sp = 10), method = "REML")
expect_numeric_equal(locked$full.sp, c(0.4, 10), tolerance = 1e-10)
expect_error(gam(G = pooled, method = "ML"), "REML")
