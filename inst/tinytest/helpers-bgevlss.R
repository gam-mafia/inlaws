expect_close <- function(a, b, tol = 1e-7, info = NA_character_) {
  expect_identical(dim(a), dim(b), info = info)
  expect_true(all(abs(a - b) <= tol * (1 + abs(b))), info = info)
}

# A smooth location, linear log spread and constant log-shape intercept
# share an offset. An omitted or misapplied offset changes predictions.
set.seed(405)
n <- 240L
d <- data.frame(x = runif(n), z = runif(n), o = runif(n, -0.12, 0.12))
f <- bgevlss()
d$y <- f$rd(cbind(1.5 * sin(5 * d$x), exp(d$o + 0.2 * d$z), exp(-1.3 + d$o)))
form <- list(y ~ s(x, k = 6) + offset(o), ~ z + offset(o), ~ offset(o))

validate_prediction <- function(b, data, likelihood_tol = 5e-6) {
  mu <- fitted(b)
  expect_identical(colnames(mu), c("location", "spread", "shape"))
  expect_true(all(is.finite(mu)))
  expect_true(all(mu[, 2:3] > 0))
  link <- predict(b, newdata = data, type = "link", se.fit = TRUE)
  response <- predict(b, newdata = data, type = "response", se.fit = TRUE)
  expect_close(response$fit, mu)
  expect_close(response$fit, cbind(link$fit[, 1], exp(link$fit[, 2:3])))
  expect_close(response$se.fit, link$se.fit * cbind(1, mu[, 2:3]), 2e-6)
  lp <- f$ll(data$y, NULL, NULL, b$prior.weights, b$family, eta = link$fit)$l
  expect_close(as.numeric(logLik(b)), lp, likelihood_tol)
}

# Reconstruct the Laplace REML criterion in the original coefficient basis.
setup <- gam(form, family = f, data = d, fit = FALSE)
reml_score <- function(b) {
  X <- predict(b, type = "lpmatrix")
  ll <- f$ll(d$y, X, coef(b), b$prior.weights, f, b$offset, deriv = 1)
  S <- matrix(0, ncol(X), ncol(X))
  ix <- setup$off[1L] + seq_len(ncol(setup$S[[1L]])) - 1L
  S[ix, ix] <- b$sp[1L] * setup$S[[1L]]
  eig <- eigen(S, symmetric = TRUE, only.values = TRUE)$values
  rank <- setup$rank[1L]
  log_det_S <- sum(log(eig[seq_len(rank)]))
  log_det_H <- 2 * sum(log(diag(chol(S - ll$lbb))))
  penalty <- drop(crossprod(coef(b), S %*% coef(b)))
  -ll$l + (penalty + log_det_H - log_det_S - (ncol(X) - rank) * log(2 * pi)) / 2
}

check_reml <- function(opt) {
  b <- gam(form, family = f, data = d, method = "REML", optimizer = opt)
  expect_identical(b$method, "REML")
  expect_identical(b$optimizer, opt)
  expect_identical(b$outer.info$conv, "full convergence")
  expect_true(is.finite(b$gcv.ubre))
  expect_true(all(is.finite(b$sp) & b$sp > 0))
  validate_prediction(b, d)
  expect_close(as.numeric(b$gcv.ubre), reml_score(b))
  b
}

# Verify the actual held-out criterion using the returned deletion predictions.
# QNCV uses a quadratic approximation about each full-data predictor vector.
validate_cv <- function(b, method, idx, gamma) {
  expect_identical(b$method, method)
  expect_identical(b$optimizer, c("outer", "bfgs"))
  expect_true(isTRUE(b$family$qapprox == (method == "QNCV")))
  expect_true(is.finite(b$gcv.ubre))
  eta <- b$linear.predictors[idx, , drop = FALSE]
  cv <- attr(b$gcv.ubre, "eta.cv")
  w <- b$prior.weights[idx]
  expect_identical(dim(cv), dim(eta))
  expect_true(all(is.finite(cv)))
  base <- f$ll(b$y[idx], NULL, NULL, w, f, eta = eta, deriv = 1, ncv = TRUE)
  if (method == "NCV") {
    exact <- f$ll(b$y[idx], NULL, NULL, w, f, eta = cv)$l
    expected <- -(gamma * exact + (1 - gamma) * base$l)
  } else {
    delta <- cv - eta
    h_delta <- vapply(
      1:3,
      function(j) {
        rowSums(base$l2[, f$tri$i2[j, ]] * delta)
      },
      numeric(length(idx))
    )
    expected <- -base$l - gamma * sum(delta * (base$l1 + h_delta / 2))
  }
  expect_close(as.numeric(b$gcv.ubre), expected)
}
