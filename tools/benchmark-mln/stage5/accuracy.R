# Score complete test compositions with the fitted parameters. The new
# samples share x with the training data but have fresh residuals and counts.
# No latent scores are estimated from these counts. Unit weights retain the
# full log mass (including the multinomial coefficient) for every row.
stage5_mass <- function(family, y, eta) {
  family$ll(y, X = NULL, coef = NULL, wt = NULL, family = family, eta = eta)$l0
}

# Compare residual covariance in log odds against the first category. In
# the Dirichlet model the log odds are differences of independent log gamma
# variables. A low shape gives large variance even at modest overdispersion.
stage5_cov_error <- function(fit, sim, response, model) {
  K <- ncol(sim$mu)
  B <- sweep(sim$B[-1L, , drop = FALSE], 2L, sim$B[1L, ], "-")
  target <- tcrossprod(B) + sim$sigma^2 * (diag(K) + 1)
  if (model == "multinomial") return(sqrt(mean(target^2)))
  if (model == "dirmult") {
    variance <- trigamma(response[, -(K + 2L), drop = FALSE] * response[, K + 2L])
    cov <- array(variance[, 1L], c(nrow(response), K, K))
    for (j in seq_len(K)) cov[, j, j] <- cov[, j, j] + variance[, j + 1L]
  } else {
    cov <- inlaws::multinomial_logistic_normal_covariance(fit, newdata = sim$test["x"])
  }
  sqrt(mean(sweep(cov, 2:3, target, "-")^2))
}

# Centre across categories before orthogonal Procrustes alignment, so the
# result is invariant to the reporting reference and factor orientation.
# Padding the rank-one fit with a zero column retains the cost of the missing
# second axis. No loading error is defined for models without factors.
stage5_loading_error <- function(fit, target) {
  est <- as.matrix(inlaws::multinomial_logistic_normal_loadings(fit))
  est <- scale(est, scale = FALSE)
  target <- scale(target, scale = FALSE)
  if (ncol(est) < ncol(target))
    est <- cbind(est, matrix(0, nrow(est), ncol(target) - ncol(est)))
  s <- svd(crossprod(est, target))
  aligned <- est %*% tcrossprod(s$u, s$v)
  sqrt(mean((aligned - target)^2))
}

accuracy <- function(fit, sim, model) {
  fam <- fit$family
  mln <- identical(fam$family, "multinomial_logistic_normal")
  y <- sim$test$y
  J <- ncol(y)
  stopifnot(identical(model, if (mln) paste0("mln", fam$rank) else fam$family),
            !mln || fam$refcat == 1L, identical(dim(sim$prob), dim(y)),
            nrow(sim$B) == J, length(sim$sigma) == 1L,
            identical(colnames(fit$y), colnames(y)))
  # Prediction sees only x. The response is used exclusively for scoring.
  x <- sim$test["x"]
  lp <- predict(fit, newdata = x, type = "link", se.fit = TRUE)
  eta <- as.matrix(lp$fit)
  mass <- stage5_mass(fam, y, eta)
  response <- predict(fit, newdata = x, type = "response")
  prob <- response[, seq_len(J), drop = FALSE]
  stopifnot(length(mass) == nrow(y), all(is.finite(mass)), all(is.finite(prob)),
            max(abs(rowSums(prob) - 1)) < 1e-7)

  # Include intercepts. Pointwise intervals condition on smoothing parameters
  # and describe the latent mean curve, excluding new-sample residual variation.
  # The first K links in a multinomial or Dirichlet-multinomial predict log
  # ratios of marginal probabilities. Their comparison to mu is a proxy only.
  ix <- seq_len(J - 1L)
  fitted_link <- eta[, ix, drop = FALSE]
  half <- qnorm(0.975) * as.matrix(lp$se.fit)[, ix, drop = FALSE]
  stopifnot(identical(dim(sim$mu), dim(fitted_link)), all(is.finite(half)))
  deviation <- fitted_link - sim$mu
  target <- if (mln) sim$mu else log(sim$prob[, -1L, drop = FALSE] / sim$prob[, 1L])
  native <- fitted_link - target
  c(test_log_mass = mean(mass),
    mu_rmse = sqrt(mean(deviation^2)), mu_coverage = mean(abs(deviation) <= half),
    link_rmse = sqrt(mean(native^2)), link_coverage = mean(abs(native) <= half),
    prob_rmse = sqrt(mean((prob - sim$prob)^2)),
    cov_rmse = stage5_cov_error(fit, sim, response, model),
    loading_rmse = if (mln && fam$rank > 0L) stage5_loading_error(fit, sim$B) else NA_real_)
}

# Change only the integration rule, retaining the fitted loading map and
# fixed coefficients. This measures sensitivity to node count, not the
# error after refitting. Select test rows evenly across the design.
mass_sensitivity <- function(fit, sim, rows = NULL) {
  f <- fit$family
  missing <- c(mass_max_change = NA_real_, mass_mean_change = NA_real_)
  if (!identical(f$family, "multinomial_logistic_normal")) return(missing)
  if (is.null(rows)) {
    n <- nrow(sim$test)
    rows <- round(seq(1L, n, length.out = min(n, 12L)))
  }
  y <- sim$test$y[rows, , drop = FALSE]
  eta <- as.matrix(predict(fit, newdata = sim$test[rows, "x", drop = FALSE], type = "link"))
  coarse <- stage5_mass(f, y, eta)
  if (f$nodes >= 60L && (!f$rank || f$factor_nodes >= 80L)) return(missing)
  f$nodes <- min(60L, f$nodes + 10L)
  f$rule <- getFromNamespace(".mln_rule", "inlaws")(f$nodes)
  if (f$rank) f$factor_nodes <- min(80L, f$factor_nodes + if (f$rank == 2L) 4L else 10L)
  delta <- abs(stage5_mass(f, y, eta) - coarse)
  c(mass_max_change = max(delta), mass_mean_change = mean(delta))
}

# Each of the K mean predictors has an intercept and one smooth. Centre
# both the design and the target over the observed x values to isolate
# the smooth effect. The projected covariance excludes intercept variance.
curve_accuracy <- function(fit, sim, model) {
  K <- ncol(sim$mu)
  X <- predict(fit, newdata = sim$test["x"], type = "lpmatrix")
  jj <- attr(X, "lpi")
  eta <- fitted(fit)[, seq_len(K), drop = FALSE]
  center <- function(x) sweep(x, 2L, colMeans(x), "-")
  target <- if (startsWith(model, "mln")) sim$mu else
    log(sim$prob[, -1L, drop = FALSE] / sim$prob[, 1L])
  se <- vapply(seq_len(K), function(j) {
    ix <- jj[[j]]
    Z <- center(X[, ix, drop = FALSE])
    stopifnot(max(abs(drop(Z %*% coef(fit)[ix]) - (eta[, j] - mean(eta[, j])))) < 1e-7)
    sqrt(pmax(0, rowSums((Z %*% fit$Vp[ix, ix, drop = FALSE]) * Z)))
  }, numeric(nrow(X)))
  delta <- center(eta) - center(target)
  latent <- center(eta) - center(sim$mu)
  c(smooth_rmse = sqrt(mean(delta^2)),
    smooth_coverage = mean(abs(delta) <= qnorm(0.975) * se),
    smooth_mu_rmse = sqrt(mean(latent^2)),
    sigma_estimate = if (startsWith(model, "mln")) exp(fitted(fit)[1L, K + 1L]) else NA_real_)
}
