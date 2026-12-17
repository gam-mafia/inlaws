# Compare each category separately so a rare category can fail on its own.
expect_close <- function(actual, expected, tol = 1e-7, info = NA_character_) {
  actual <- as.numeric(actual)
  expected <- as.numeric(expected)
  expect_length(actual, length(expected), info = info)
  expect_true(all(is.finite(actual)), info = info)
  expect_true(all(is.finite(expected)), info = info)
  expect_true(
    all(abs(actual - expected) <= tol * pmax(1, abs(expected))),
    info = info
  )
}

# Independently multiply successive adjacent odds and normalize their product.
probability <- function(eta) {
  odds <- exp(cbind(eta[, 1L], eta[, 1L] - eta[, -1L, drop = FALSE]))
  mass <- matrix(1, nrow(eta), ncol(eta) + 1L)
  for (j in seq_len(ncol(eta))) {
    mass[, j + 1L] <- mass[, j] * odds[, j]
  }
  mass / rowSums(mass)
}

observed_log_prob <- function(y, eta) {
  log(probability(eta)[cbind(seq_along(y), y)])
}

R <- 4L
family <- adjacent_category(R)

# Simulate four categories with smooth location and first free threshold.
# The other free threshold has a constant effect and an offset.
set.seed(327)
n <- 480L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.2, 0.2),
  b = runif(n, -0.2, 0.2),
  c = runif(n, -0.2, 0.2),
  w = rep(c(0.75, 1, 1.25), length.out = n)
)
d$w[4L] <- 0
eta <- with(
  d,
  cbind(
    0.3 + 1.3 * sin(4 * pi * x) + a,
    0.6 + 1.35 * cos(4 * pi * z) + b,
    -0.6 + c
  )
)
cumulative <- t(apply(probability(eta), 1L, cumsum))
d$y <- 1L + rowSums(cumulative < runif(n))
formula <- adjacent_category_formula(
  y ~ s(x, k = 8) + offset(a),
  family,
  thresholds = list(~ s(z, k = 8) + offset(b), ~ 1 + offset(c))
)
fixed_formula <- list(
  y ~ s(x, k = 8, sp = 1) + offset(a),
  ~ s(z, k = 8, sp = 1) + offset(b),
  ~ 1 + offset(c)
)

# Delete pairs and score them in reverse order to expose indexing mistakes.
ends <- seq(2L, n, by = 2L)
held_rows <- as.vector(rbind(ends, ends - 1L))
nei <- list(
  a = seq_len(n),
  ma = ends,
  d = held_rows,
  md = ends,
  jackknife = FALSE
)
gamma <- 1.15
fit_model <- function(method, form = formula) {
  if (method == "REML") {
    return(gam(
      formula = form,
      data = d,
      weights = w,
      family = family,
      method = method
    ))
  }
  gam(
    formula = form,
    data = d,
    weights = w,
    family = family,
    method = method,
    nei = nei,
    gamma = gamma
  )
}

# Estimate two smoothing parameters and require an improvement over
# fixing both at one. Use the independent odds to check the fitted mass.
check_fit <- function(method) {
  fit <- fit_model(method)
  expect_identical(fit$method, method)
  expect_length(fit$sp, 2L)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0))
  expect_true(all(is.finite(fit$Vp)))
  expect_true(is.finite(fit$gcv.ubre))
  expect_identical(fit$outer.info$conv, "full convergence")
  fixed <- fit_model(method, fixed_formula)
  expect_true(as.numeric(fit$gcv.ubre) < as.numeric(fixed$gcv.ubre) - 0.01)
  expect_close(
    as.numeric(logLik(fit)),
    sum(d$w * observed_log_prob(d$y, fitted(fit)))
  )
  fit
}
