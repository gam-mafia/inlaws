source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-extended-beta.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)
jet <- getFromNamespace(".xb_derivatives", "inlaws")

# Independently simulated responses and offsets in each predictor. A single
# free smoother makes the full REML score easy to reconstruct from its penalty.
set.seed(981)
n <- 300L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.13, 0.13),
  b = runif(n, -0.1, 0.1),
  c = runif(n, -0.08, 0.08)
)
d$y <- draw(cbind(
  1.5 * sin(2 * pi * d$x) + d$a,
  1.2 + 0.6 * d$z + d$b,
  -1.2 + 0.5 * d$z + d$c
))
d$w <- rep(c(0, 0.5, 2, 1, 1, 1), length.out = n)
form <- list(y ~ s(x, k = 6) + offset(a), ~ z + offset(b), ~ z + offset(c))
setup <- gam(form, family = f, data = d, weights = w, fit = FALSE)
expect_length(setup$sp, 1L)
expect_true(setup$sp < 0)
fit_method <- function(method, ...) {
  fit <- gam(form, family = f, data = d, weights = w, method = method, ...)
  expect_identical(fit$method, method)
  expect_identical(fit$outer.info$conv, "full convergence")
  expect_length(fit$sp, 1L)
  expect_true(fit$sp > 0)
  expect_true(is.finite(fit$sp))
  expect_true(all(is.finite(coef(fit))))
  expect_true(is.finite(fit$gcv.ubre))
  eta <- predict(fit, type = "link", se.fit = TRUE)
  response <- predict(fit, type = "response", se.fit = TRUE)
  p <- parameters(eta$fit)
  expect_identical(dim(response$fit), c(n, 8L))
  expect_identical(dim(response$fit), dim(response$se.fit))
  expect_reference_equal(fitted(fit), p, tolerance = 1e-8)
  expect_reference_equal(response$fit[, 1:3], p, tolerance = 1e-8)
  delta <- cbind(p[, 1L] * (1 - p[, 1L]), p[, 2:3, drop = FALSE])
  expect_reference_equal(
    response$se.fit[, 1:3],
    delta * eta$se.fit,
    tolerance = 1e-8
  )
  expect_reference_equal(response$fit[, 4L], f$cdf(0, p), tolerance = 1e-8)
  distribution <- f$gratia_diagnostics(
    p,
    wt = d$w,
    scale = 1,
    y = d$y,
    eta = eta$fit
  )
  expect_reference_equal(
    response$fit[, 6L],
    distribution$cdf_left(1, lower_tail = FALSE),
    tolerance = 1e-8
  )
  expect_reference_equal(
    rowSums(response$fit[, 4:6]),
    rep(1, n),
    tolerance = 1e-8
  )
  expect_reference_equal(
    response$fit[, 7L],
    distribution$mean,
    tolerance = 1e-8
  )
  expect_reference_equal(
    response$fit[, 8L],
    distribution$variance,
    tolerance = 1e-8
  )
  expect_reference_equal(
    as.numeric(logLik(fit)),
    sum(d$w * reference_ll(d$y, p)),
    tolerance = 1e-8
  )
  fit
}
reml <- fit_method("REML")
X <- predict(reml, type = "lpmatrix")
response <- predict(reml, type = "response", se.fit = TRUE)
for (i in c(2L, 150L, 299L)) {
  eta_i <- reml$linear.predictors[i, , drop = FALSE]
  response_at <- function(eta) drop(f$predict(family = f, eta = eta)$fit)
  d_response <- vapply(
    1:3,
    function(j) {
      h <- matrix(0, 1L, 3L)
      h[j] <- 1e-4
      (response_at(eta_i + h) - response_at(eta_i - h)) / (2 * h[j])
    },
    numeric(ncol(response$fit))
  )
  X_i <- matrix(0, 3L, ncol(X))
  for (j in 1:3) {
    X_i[j, attr(X, "lpi")[[j]]] <- X[i, attr(X, "lpi")[[j]]]
  }
  J <- d_response %*% X_i
  expect_reference_equal(
    response$se.fit[i, ],
    sqrt(diag(J %*% reml$Vp %*% t(J))),
    tolerance = 1e-6,
    info = paste("index", i)
  )
}
ll <- f$ll(d$y, X, coef(reml), d$w, f, reml$offset, deriv = 1L)
S <- matrix(0, ncol(X), ncol(X))
ix <- setup$off[1L] + seq_len(ncol(setup$S[[1L]])) - 1L
S[ix, ix] <- reml$sp[1L] * setup$S[[1L]]
rank <- setup$rank[1L]
log_det_S <- sum(log(eigen(
  S,
  symmetric = TRUE,
  only.values = TRUE
)$values[seq_len(rank)]))
log_det_H <- 2 * sum(log(diag(chol(S - ll$lbb))))
penalty <- drop(crossprod(coef(reml), S %*% coef(reml)))
reml_score <- -ll$l +
  (penalty + log_det_H - log_det_S - (ncol(X) - rank) * log(2 * pi)) / 2
expect_reference_equal(as.numeric(reml$gcv.ubre), reml_score, tolerance = 1e-8)

# Actual NCV and QNCV scores on paired deletions with reordered predictions.
# Compare exact held-out likelihood to the prediction-scale quadratic variant.
idx <- c(seq(2, n, by = 2), seq(1, n, by = 2))
nei <- list(
  a = seq_len(n),
  ma = seq(2, n, by = 2),
  d = idx,
  md = seq(2, n, by = 2),
  jackknife = FALSE
)
gamma <- 1.1
cv_scores <- numeric(2L)
cv_sp <- cv_scores
for (method in c("NCV", "QNCV")) {
  fit <- fit_method(method, nei = nei, gamma = gamma)
  expect_identical(
    fit$family$qapprox,
    method == "QNCV",
    info = paste("method", method)
  )
  eta <- fit$linear.predictors[idx, , drop = FALSE]
  held_out <- attr(fit$gcv.ubre, "eta.cv")
  expect_identical(dim(held_out), dim(eta), info = paste("method", method))
  expect_true(all(is.finite(held_out)), info = paste("method", method))
  w <- d$w[idx]
  y <- d$y[idx]
  train_ll <- sum(w * reference_ll(y, parameters(eta)))
  if (method == "NCV") {
    held_ll <- sum(w * reference_ll(y, parameters(held_out)))
    expected <- -train_ll - gamma * (held_ll - train_ll)
  } else {
    j <- jet(y, eta, w, order = 2L)
    shift <- held_out - eta
    h_shift <- vapply(
      1:3,
      function(k) rowSums(j$l2[, f$tri$i2[k, ]] * shift),
      numeric(n)
    )
    expected <- -train_ll - gamma * sum(shift * (j$l1 + h_shift / 2))
  }
  expect_reference_equal(
    as.numeric(fit$gcv.ubre),
    expected,
    tolerance = 1e-8,
    info = paste("method", method)
  )
  i <- if (method == "NCV") 1L else 2L
  cv_sp[i] <- fit$sp
  cv_scores[i] <- fit$gcv.ubre
}
expect_true(all(abs(log(cv_sp / reml$sp)) > 0.01))
expect_true(abs(diff(cv_scores)) > 1e-4)

dg <- f$gratia_diagnostics(fitted(reml), d$w, 1, d$y, reml$linear.predictors)
expect_reference_equal(
  residuals(reml, type = "response"),
  d$y - dg$mean,
  tolerance = 1e-8
)
expect_reference_equal(
  residuals(reml, type = "pearson"),
  sqrt(d$w) * (d$y - dg$mean) / sqrt(dg$variance),
  tolerance = 1e-8
)

# The full distribution hook is supported by recent versions of gratia.
if (
  requireNamespace("gratia", quietly = TRUE) &&
    exists(
      "response_distribution",
      envir = asNamespace("gratia"),
      inherits = FALSE
    )
) {
  adapter <- getFromNamespace("response_distribution", "gratia")(reml)
  expect_reference_equal(adapter$mean, dg$mean, tolerance = 1e-8)
  expect_reference_equal(adapter$variance, dg$variance, tolerance = 1e-8)
  lo <- dg$cdf_left(d$y)
  hi <- dg$cdf(d$y)
  pit <- gratia::quantile_residuals(reml, type = "pit", seed = 22)
  qr <- gratia::quantile_residuals(reml, type = "quantile", seed = 22)
  atoms <- d$y == 0 | d$y == 1
  expect_true(all(is.finite(qr)))
  expect_true(all(pit[atoms] > lo[atoms] & pit[atoms] < hi[atoms]))
  expect_reference_equal(pit[!atoms], hi[!atoms], tolerance = 1e-8)
  expect_reference_equal(qnorm(pit), qr, tolerance = 1e-8)
  prediction <- gratia::dharma_residuals(reml, n = 20L, seed = 23)
  expect_length(prediction, n)
  expect_true(all(prediction >= 0 & prediction <= 1))
  app <- gratia::appraise(reml, seed = 24)
  simulated <- gratia::appraise(
    reml,
    method = "simulate",
    type = "pearson",
    use_worm = TRUE,
    n_simulate = 8L,
    ppcheck = TRUE,
    n_ppc = 5L,
    seed = 25
  )
  render <- function(...) {
    file <- tempfile(fileext = ".pdf")
    grDevices::pdf(file)
    on.exit({
      grDevices::dev.off()
      unlink(file)
    })
    for (plot in list(...)) {
      print(plot)
    }
  }
  render(app, simulated)
}
