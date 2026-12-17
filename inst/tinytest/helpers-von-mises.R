expect_close <- function(x, y, tol = 1e-7, info = NA_character_) {
  expect_identical(dim(x), dim(y), info = info)
  expect_equal(x, y, tolerance = tol, check.attributes = FALSE, info = info)
}

wrap <- function(x) (x + pi) %% (2 * pi) - pi

# Use a uniform proposal to keep the fitting fixture independent of the
# family's sampler and its random-number consumption.
draw_angles <- function(mu, kappa) {
  kappa <- rep_len(kappa, length(mu))
  y <- numeric(length(mu))
  pending <- seq_along(mu)
  while (length(pending)) {
    delta <- runif(length(pending), -pi, pi)
    accept <- log(runif(length(pending))) <
      -2 * kappa[pending] * sin(delta / 2)^2
    y[pending[accept]] <- wrap(mu[pending[accept]] + delta[accept])
    pending <- pending[!accept]
  }
  y
}

von_mises_log_density <- function(y, eta) {
  kappa <- exp(eta[, 2L])
  kappa *
    (cos(y - 2 * atan(eta[, 1L])) - 1) -
    log(2 * pi * besselI(kappa, 0, expon.scaled = TRUE))
}

# Estimate direction and log concentration with separate covariates,
# smooths and offsets. Check predictions after changing both offsets.
set.seed(489)
n <- 280L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.12, 0.12),
  b = runif(n, -0.15, 0.15)
)
d$y <- draw_angles(
  2 * atan(0.25 + sin(2 * pi * d$x) + d$a),
  exp(1.45 + sin(2 * pi * d$z) + d$b)
)
f <- von_mises()
form <- list(y ~ s(x, k = 7) + offset(a), ~ s(z, k = 7) + offset(b))
setup <- gam(form, family = f, data = d, fit = FALSE)

check_prediction <- function(fit) {
  pars <- fitted(fit)
  expect_identical(colnames(pars), c("mu", "kappa"))
  expect_true(all(is.finite(pars)))
  expect_true(all(pars[, 1L] >= -pi & pars[, 1L] < pi))
  expect_true(all(pars[, 2L] > 0))
  expect_close(predict(fit, type = "response"), pars)
  expect_close(predict(fit, type = "link"), fit$linear.predictors)
  newdata <- d[seq(2L, n, by = 3L), ]
  newdata$a <- newdata$a + 0.07
  newdata$b <- newdata$b - 0.05
  link <- predict(fit, newdata = newdata, type = "link", se.fit = TRUE)
  response <- predict(fit, newdata = newdata, type = "response", se.fit = TRUE)
  expect_close(
    response$fit,
    cbind(2 * atan(link$fit[, 1L]), exp(link$fit[, 2L]))
  )
  derivative <- cbind(2 / (1 + link$fit[, 1L]^2), response$fit[, 2L])
  expect_close(response$se.fit, derivative * link$se.fit)
  expect_close(
    as.numeric(logLik(fit)),
    sum(von_mises_log_density(fit$y, fit$linear.predictors))
  )
}

# Reconstruct the Laplace REML criterion in the original coefficient basis.
reml_score <- function(fit) {
  X <- predict(fit, type = "lpmatrix")
  ll <- f$ll(fit$y, X, coef(fit), fit$prior.weights, f, setup$offset, deriv = 1)
  S <- matrix(0, ncol(X), ncol(X))
  for (j in seq_along(setup$S)) {
    idx <- setup$off[j] - 1L + seq_len(ncol(setup$S[[j]]))
    S[idx, idx] <- S[idx, idx] + fit$sp[j] * setup$S[[j]]
  }
  rank <- sum(setup$rank)
  eig <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  log_det_S <- sum(log(eig[seq_len(rank)]))
  log_det_H <- 2 * sum(log(diag(chol(S - ll$lbb))))
  penalty <- drop(crossprod(coef(fit), S %*% coef(fit)))
  -ll$l + (penalty + log_det_H - log_det_S - (ncol(X) - rank) * log(2 * pi)) / 2
}

# Check that NCV scores the held-out likelihood and QNCV uses its quadratic
# approximation about the full-data predictors. Both use deletion predictions.
cv_score <- function(fit, idx = seq_along(fit$y), gamma = 1) {
  cv <- attr(fit$gcv.ubre, "eta.cv")
  eta <- fit$linear.predictors[idx, , drop = FALSE]
  y <- fit$y[idx]
  w <- fit$prior.weights[idx]
  expect_identical(dim(cv), dim(eta))
  expect_true(all(is.finite(cv)))
  expect_true(max(abs(cv - eta)) > 0.01)
  base <- sum(w * von_mises_log_density(y, eta))
  if (fit$method == "NCV") {
    return(-gamma * sum(w * von_mises_log_density(y, cv)) - (1 - gamma) * base)
  }
  ll <- f$ll(y, NULL, NULL, w, f, eta = eta, deriv = 1, ncv = TRUE)
  delta <- cv - eta
  h_delta <- vapply(
    1:2,
    function(j) {
      rowSums(ll$l2[, f$tri$i2[j, ], drop = FALSE] * delta)
    },
    numeric(length(idx))
  )
  -base - gamma * sum(delta * (ll$l1 + h_delta / 2))
}

fit_angles <- function(method) {
  fit <- gam(form, data = d, family = f, method = method)
  expect_identical(fit$method, method)
  expect_length(fit$sp, 2L)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0))
  expect_identical(fit$outer.info$conv, "full convergence")
  expect_true(is.finite(fit$gcv.ubre))
  if (method == "REML") {
    expect_close(as.numeric(fit$gcv.ubre), reml_score(fit))
  } else {
    expect_identical(fit$optimizer, c("outer", "bfgs"))
    expect_true(isTRUE(fit$family$qapprox == (method == "QNCV")))
    expect_close(as.numeric(fit$gcv.ubre), cv_score(fit))
  }
  check_prediction(fit)
  fit
}

# The model frame keeps degrees, whereas fitting and prediction should
# agree with a fit to the equivalent responses in radians.
check_degrees <- function(method, reference) {
  degrees <- d
  degrees$y <- (d$y * 180 / pi) %% 360
  fit <- gam(
    form,
    data = degrees,
    family = von_mises(period = 360),
    method = method
  )
  expect_identical(fit$method, method)
  expect_identical(unname(model.response(model.frame(fit))), degrees$y)
  expect_close(fit$y, reference$y, tol = 1e-12)
  expect_close(fit$sp, reference$sp, tol = 1e-5)
  expect_close(
    as.numeric(fit$gcv.ubre),
    as.numeric(reference$gcv.ubre),
    tol = 1e-5
  )
  expect_close(
    as.numeric(logLik(fit)),
    as.numeric(logLik(reference)),
    tol = 1e-5
  )
  expect_close(fitted(fit), fitted(reference), tol = 1e-5)
  expect_close(
    residuals(fit, type = "response"),
    residuals(reference, type = "response"),
    tol = 1e-5
  )
  check_prediction(fit)
}
