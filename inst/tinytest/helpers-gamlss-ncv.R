# Give the two linear predictors different offsets. Use the same random
# covariates for every family to isolate the effect of the response type.
gamlss_data <- function() {
  set.seed(29)
  n <- 140L
  dat <- data.frame(
    x = runif(n),
    a = runif(n, -0.1, 0.1),
    b = runif(n, -0.1, 0.1)
  )

  # The beta draw serves as a binomial success probability and as one
  # component of a two-part composition. Vary the number of trials by row.
  mu <- plogis(-0.3 + sin(6 * dat$x) + dat$a)
  dat$proportion <- rbeta(n, shape1 = 8 * mu, shape2 = 8 * (1 - mu))
  total <- sample(8:20, n, replace = TRUE)
  dat$success <- rbinom(n, size = total, prob = dat$proportion)
  dat$failure <- total - dat$success
  dat
}

# One smooth on the first predictor gives a single smoothing parameter.
# The second predictor estimates an intercept with a known offset.
gamlss_model <- list(y ~ s(x, k = 6) + offset(a), ~ offset(b))

# Compare the analytic derivatives of both criteria with central differences
# around the REML coefficients. The direction db perturbs both predictors
# together, so the Hessian and its derivative must include mixed terms.
check_gamlss_gradient <- function(fit, dat, name) {
  # Delete 4:6 twice and score row 5 for both deletions. The second group
  # scores two observations. This checks repeated and reordered predictions
  # with different numbers of deletion and prediction rows.
  neighbours <- list(
    a = c(4:6, 20:22, 4:6, 39:41),
    ma = c(3, 6, 9, 12),
    d = c(5, 21, 22, 5, 40),
    md = c(1, 3, 4, 5),
    jackknife = FALSE
  )
  X <- predict(fit, type = "lpmatrix")
  beta <- coef(fit)
  offsets <- list(dat$a, dat$b)
  weights <- seq(0.7, 1.3, length.out = nrow(dat))
  db <- matrix(seq(-0.2, 0.2, length.out = length(beta)), ncol = 1L)
  family <- fit$family
  score <- function(step, gradient = FALSE) {
    b <- beta + step * db[, 1]
    likelihood <- family$ll(
      fit$y, X, b, weights, family, offset = offsets,
      deriv = if (gradient) 3 else 1, d1b = db, ncv = TRUE
    )
    likelihood$gamma <- 1.3

    # A fixed identity penalty keeps the curvature positive definite while
    # differencing. Only the centre needs third derivatives to obtain dH.
    hessian <- -likelihood$lbb + diag(1, length(b))
    family$ncv(
      X, fit$y, weights, neighbours, b, family, likelihood,
      R = chol(hessian), offset = offsets, dH = likelihood$d1H,
      db = db, deriv = gradient
    )
  }
  h <- 1e-4
  for (method in c("NCV", "QNCV")) {
    label <- paste(name, method)
    family$qapprox <- method == "QNCV"
    centre <- score(0, gradient = TRUE)
    difference <- (score(h)$NCV - score(-h)$NCV) / (2 * h)
    expect_numeric_equal(
      centre$NCV1, difference, tolerance = 1e-5,
      info = paste(label, "directional derivative")
    )
    expect_identical(
      dim(centre$Vg), c(1L, 1L),
      info = paste(label, "one smoothing direction")
    )
  }
}

# Select smoothness by ordinary and quadratic leave-one-out NCV. Use a
# fresh family each time to avoid carrying state between optimisations.
check_gamlss_selection <- function(constructor, dat, name) {
  for (method in c("NCV", "QNCV")) {
    label <- paste(name, method)
    fit <- gam(
      gamlss_model, family = constructor(), data = dat,
      method = method, gamma = 1.3
    )
    expect_identical(fit$method, method, info = label)
    expect_true(is.finite(fit$gcv.ubre), info = label)
    expect_length(fit$sp, 1L, info = label)
    expect_true(all(is.finite(coef(fit))), info = label)
  }
}
