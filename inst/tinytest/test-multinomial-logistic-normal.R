source("helpers.R", local = TRUE)

set.seed(78)
n <- 65L
d <- data.frame(x = runif(n), z = runif(n))
a <- cbind(0, sin(2 * pi * d$x), d$z * 2 - 1)
prob <- exp(a + matrix(rnorm(n * 3, sd = 0.45), n, 3))
d$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1, i %% 22 + 15, prob[i, ]))
}, integer(3)))
colnames(d$y) <- c("a", "b", "c")
d$w <- rep(c(0.5, 1, 1.5, 1), length.out = n)
d$w[8] <- 0
d$o <- d$x / 5
forms <- list(y ~ s(x, k = 5) + offset(o), ~ z, ~ 1)
family <- multinomial_logistic_normal(2, refcat = "a")

# Fit both REML optimisers with an estimated SD. Offsets and weights apply
# to entire count vectors, as does each NCV deletion.
reml <- gam(forms, data = d, weights = w, family = family, method = "REML")
efs <- gam(forms, data = d, weights = w, family = family, method = "REML",
           optimizer = "efs")
for (fit in list(reml, efs)) {
  expect_true(fit$outer.info$conv == "full convergence")
  expect_true(fit$method == "REML")
  expect_true(length(fit$sp) == 1L && fit$sp > 0)
  expect_true(all(is.finite(vcov(fit))))
  expect_true(abs(exp(coef(fit)[length(coef(fit))]) - 0.45) < 0.15)
  expect_true(fit$null.deviance > deviance(fit))
  expect_numeric_equal(sum(residuals(fit)^2), deviance(fit), tolerance = 1e-7)
  ll <- multinomial_logistic_normal_log_mass(fit, d$y)
  expect_numeric_equal(logLik(fit), sum(ll * d$w), tolerance = 1e-7)
  expect_numeric_equal(deviance(fit), -2 * sum(ll * d$w), tolerance = 1e-7)
  ix <- 6:2
  expect_numeric_equal(
    multinomial_logistic_normal_log_mass(fit, d$y[ix, ], d[ix, ]),
    ll[ix], tolerance = 1e-7)
}
expect_numeric_equal(predict(reml, type = "response"), predict(efs, type = "response"),
                     tolerance = 0.003)
null <- gam(list(y ~ 1 + offset(o), ~ 1, ~ 1), data = d, weights = w,
            family = family, method = "REML")
expect_numeric_equal(reml$null.deviance, deviance(null), tolerance = 1e-6)

# Score reordered, overlapping neighbourhoods using the held-out predictors.
# For QNCV differentiate the log mass along the deletion direction.
rows <- rev(seq_len(n))
dropped <- lapply(rows, function(i) if (i %% 6L == 0L) c(i - 1L, i) else i)
nei <- list(a = unlist(dropped), ma = cumsum(lengths(dropped)), d = rows,
            md = seq_len(n), jackknife = FALSE)
for (method in c("NCV", "QNCV")) {
  fit <- gam(forms, data = d, weights = w, family = family, method = method, nei = nei)
  expect_true(fit$outer.info$conv == "full convergence")
  expect_identical(fit$method, method)
  eta <- predict(fit, type = "link")[rows, , drop = FALSE]
  held <- attr(fit$NCV, "eta.cv")
  expect_identical(dim(held), dim(eta))
  expect_true(max(abs(held - eta)) > 1e-3)
  log_score <- function(x) fit$family$ll(d$y[rows, ], NULL, NULL, d$w[rows],
                                          fit$family, eta = x)$l
  if (method == "NCV") {
    value <- log_score(held)
  } else {
    h <- 0.002
    left <- log_score(eta - h * (held - eta))
    right <- log_score(eta + h * (held - eta))
    base <- log_score(eta)
    value <- base + (right - left) / (2 * h) + (left + right - 2 * base) / (2 * h^2)
  }
  expect_numeric_equal(fit$NCV, -value, tolerance = 1e-6)
}

# Zero variation gives the ordinary grouped likelihood with any reference.
fixed <- multinomial_logistic_normal(2, sigma = 0, refcat = 3)
f <- multinomial_logistic_normal_formula(y ~ x, fixed)
expect_length(f, 2L)
g <- gam(f, family = fixed, data = d, method = "REML")
ref <- gam(list(y ~ x, ~ x), data = d, family = multinomial(2), method = "REML")
expect_numeric_equal(logLik(g), logLik(ref), tolerance = 1e-7)
expect_numeric_equal(predict(g, type = "response"), predict(ref, type = "response"),
                     tolerance = 1e-6)
expect_numeric_equal(multinomial_logistic_normal_center(g), predict(g, type = "response"),
                     tolerance = 1e-7)

# The shared log SD can itself have covariates.
f <- multinomial_logistic_normal_formula(y ~ x, family, scale = ~ z)
fit <- gam(f, family = family, data = d, method = "REML")
expect_true(all(is.finite(coef(fit))))
expect_true(stats::sd(fitted(fit)[, 3L]) > 0)
nd <- d[1:3, , drop = FALSE]
nd$z[2L] <- NA
score <- multinomial_logistic_normal_log_mass(fit, nd$y, nd)
expect_true(is.na(score[2L]) && all(score[c(1, 3)] < 0))
nd$z[2L] <- 15 / coef(fit)[length(coef(fit))]
expect_error(multinomial_logistic_normal_log_mass(fit, nd$y, nd), "numerical range")

expect_error(multinomial_logistic_normal(-1), "positive integer")
expect_error(multinomial_logistic_normal(2, refcat = 4), "refcat")
expect_error(multinomial_logistic_normal(2, sigma = c(1, 2)), "sigma")
expect_error(multinomial_logistic_normal(2, sigma = -1), "sigma")
expect_error(multinomial_logistic_normal(2, nodes = 2L), "nodes")
expect_error(multinomial_logistic_normal_formula(y ~ 1, fixed, ~ z), "fixed")
expect_error(gam(forms, data = d, family = family, method = "ML"), "REML")
setup <- gam(forms, data = d, family = family, fit = FALSE)
expect_error(gam(G = setup, method = "ML"), "REML")
expect_error(multinomial_logistic_normal_log_mass(fit, d$y[, 3:1]), "order")
expect_error(multinomial_logistic_normal_log_mass(fit, d$y[1:2, ]), "row")
expect_error(gam(forms, data = d, family = multinomial_logistic_normal(2, refcat = "absent")),
             "unique response")
expect_error(gam(forms[1:2], data = d, family = family), "predictors|formula")
bad <- d
bad$y[1, 1] <- 0.2
expect_error(gam(forms, family = family, data = bad), "integers")
bad$y[1, ] <- 0
expect_error(gam(forms, family = family, data = bad), "positive")
bad <- d
bad$y[, 1L] <- 0
expect_error(gam(forms, family = family, data = bad), "category")
bad$y <- diag(3)[rep(1:3, length.out = n), ]
expect_error(gam(forms, family = family, data = bad), "totals greater")
