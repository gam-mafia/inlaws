source("helpers-zibeta-binomial.R", local = TRUE)
expect_inherits(family, "general.family")
expect_true(family$nlp == 3L)

# Enumerate all possible counts for each trial total. Include a row with
# no trials and distinguish a structural zero from a sampling zero.
trials <- c(0L, 1L, 6L, 9L)
y <- c(0L, 0L, 2L, 9L)
par <- cbind(
  mu = c(0.4, 0.25, 0.45, 0.68),
  phi = c(0.7, 1, 5, 8),
  zi = c(0.2, 0.4, 0.25, 0.3)
)
diagnostic <- family$gratia_diagnostics(
  par,
  c(1, 1, 2, 1),
  1,
  cbind(y, trials - y),
  NULL
)
for (i in seq_along(y)) {
  k <- seq.int(0, trials[i])
  pmf <- mass(k, trials[i], par[i, 1], par[i, 2], par[i, 3])
  expect_close(sum(pmf), 1, info = paste("index", i))
  expect_close(
    diagnostic$cdf(y)[i],
    sum(pmf[k <= y[i]]),
    info = paste("index", i)
  )
  expect_close(
    diagnostic$cdf_left(y)[i],
    sum(pmf[k < y[i]]),
    info = paste("index", i)
  )
  expect_close(
    diagnostic$cdf_left(y + .5)[i],
    sum(pmf[k <= y[i]]),
    info = paste("index", i)
  )
  expect_close(
    exp(diagnostic$cdf(y, log_p = TRUE, lower_tail = FALSE)[i]),
    sum(pmf[k > y[i]]),
    info = paste("index", i)
  )
  expect_close(diagnostic$mean[i], sum(k * pmf), info = paste("index", i))
  expect_close(
    diagnostic$variance[i],
    sum((k - diagnostic$mean[i])^2 * pmf),
    info = paste("index", i)
  )
  if (trials[i] > 0) {
    expect_true(diagnostic$cdf(0)[i] > par[i, "zi"], info = paste("index", i))
  }
}
expect_true(all(diagnostic$cdf_left(0) == 0))
expect_true(all(diagnostic$cdf_left(0, log_p = TRUE) == -Inf))
prob <- c(0.99, 0.7, 0.6, 0.92)
quantile <- diagnostic$qf(prob)
expect_true(all(
  diagnostic$cdf_left(quantile) < prob & prob <= diagnostic$cdf(quantile)
))
expect_close(
  diagnostic$qf(log1p(-prob), log_p = TRUE, lower_tail = FALSE),
  quantile
)
set.seed(8353)
draw <- replicate(3000L, diagnostic$rd())
expect_true(all(draw >= 0 & draw <= trials))
expect_true(all(draw == round(draw)))
expect_close(rowMeans(draw == 0), diagnostic$cdf(0), .035)
expect_close(rowMeans(draw), diagnostic$mean, .07)

# A rounded structural-zero probability still gives nonzero log-scale tails
# when the fitted predictor is available.
e <- cbind(qlogis(0.35), log(6), 40)
tiny <- family$gratia_diagnostics(
  cbind(0.35, 6, plogis(40)),
  1,
  1,
  cbind(0, 12),
  e
)
ref_upper <- log1p(-mass(0, 12, 0.35, 6, 0)) + plogis(-40, log.p = TRUE)
expect_close(tiny$cdf(0, log_p = TRUE, lower_tail = FALSE), ref_upper, 1e-10)
expect_close(tiny$cdf(0, log_p = TRUE) / log1p(-exp(ref_upper)), 1, 1e-10)
expect_true(tiny$cdf_left(0, log_p = TRUE) == -Inf)

# A count can equal the mixture mean while remaining away from the
# conditional saturated model. Its deviance residual must still contribute.
tied <- family$gratia_diagnostics(cbind(0.5, 6, 0.5), 1, 1, cbind(2, 6), NULL)
expect_true(tied$diagnostic_residuals(2, "response") == 0)
expect_true(tied$diagnostic_residuals(2, "deviance") > 0)

# REML should improve on unit penalties for all three predictors together.
method <- "REML"
fit <- fit_model(method)
expect_identical(fit$method, method)
expect_length(fit$sp, 3L)
expect_true(all(is.finite(fit$sp) & fit$sp > 0))
expect_true(all(is.finite(fit$Vp)))
expect_true(is.finite(fit$gcv.ubre))
expect_identical(fit$outer.info$conv, "full convergence")

# An independently scored fixed-penalty fit checks that each method took
# an optimization step with the requested criterion.
fixed <- fit_model(method, sp = rep(1, 3))
expect_true(as.numeric(fit$gcv.ubre) < as.numeric(fixed$gcv.ubre) - 0.01)
expect_true(is.null(family$trials))
expect_close(fit$family$trials, d$m)
pars <- fitted(fit)
expect_identical(colnames(pars), c("mu", "phi", "zi"))
expect_close(
  as.numeric(logLik(fit)),
  sum(log(mass(d$y, d$m, pars[, 1L], pars[, 2L], pars[, 3L])))
)

# Reconstruct the Laplace REML score from the penalized coefficient Hessian.
setup <- gam(form, data = d, family = family, fit = FALSE)
X <- predict(fit, type = "lpmatrix")
S <- matrix(0, ncol(X), ncol(X))
for (j in seq_along(setup$S)) {
  block <- setup$off[j] - 1L + seq_len(ncol(setup$S[[j]]))
  S[block, block] <- S[block, block] + fit$sp[j] * setup$S[[j]]
}
rank <- sum(setup$rank)
log_det_S <- sum(log(eigen(
  S,
  symmetric = TRUE,
  only.values = TRUE
)$values[seq_len(rank)]))
ll <- fit$family$ll(
  fit$y,
  X,
  coef(fit),
  fit$prior.weights,
  fit$family,
  offset = fit$offset,
  deriv = 1L
)
log_det_H <- 2 * sum(log(diag(chol(S - ll$lbb))))
penalty <- drop(crossprod(coef(fit), S %*% coef(fit)))
expected <- -ll$l +
  (penalty + log_det_H - log_det_S - (ncol(X) - rank) * log(2 * pi)) / 2
expect_close(as.numeric(fit$gcv.ubre), expected, 1e-8)

# Proportions with trial weights give the same model as grouped counts.
propform <- form
propform[[1L]] <- y / m ~ s(x, k = 5) + offset(a)
prop <- gam(propform, data = d, weights = m, family = family, method = "REML")
expect_close(coef(prop), coef(fit), 1e-5)
expect_close(prop$family$trials, d$m)
expect_close(prop$prior.weights, rep(1, n))
# The trial totals enter the mass once, even though supplied in weights.
prop_pars <- fitted(prop)
prop_dist <- prop$family$gratia_diagnostics(
  prop_pars, prop$prior.weights, 1, prop$y, prop$linear.predictors
)
expect_close(
  prop_dist$log_lik(prop$y),
  log(mass(d$y, d$m, prop_pars[, 1], prop_pars[, 2], prop_pars[, 3]))
)

# Positive case weights act like replication. Zero weights and zero totals do
# not contribute, while subset and missing-row removal keep the totals aligned.
linear <- list(
  cbind(y, m - y) ~ x + offset(a),
  ~ z + offset(b),
  ~ u + offset(c)
)
dz <- d
dz$m[3L] <- 0L
dz$y[3L] <- dz$m[3L]
dz$w[4L] <- 0
dz$u[5L] <- NA_real_
keep <- setdiff(seq_len(n), c(2L, 5L))
weighted <- gam(
  linear,
  data = dz,
  subset = -2L,
  weights = w,
  family = family,
  method = "REML"
)
dr <- dz[rep(keep, dz$w[keep]), ]
replicated <- gam(linear, data = dr, family = family, method = "REML")
expect_close(weighted$y, dz$y[keep])
expect_close(weighted$family$trials, dz$m[keep])
expect_close(weighted$prior.weights, dz$w[keep])
expect_close(coef(weighted), coef(replicated), 1e-5)
expect_close(as.numeric(logLik(weighted)), as.numeric(logLik(replicated)))
r <- weighted$family$gratia_diagnostics(
  fitted(weighted),
  weighted$prior.weights,
  1,
  weighted$y,
  weighted$linear.predictors
)
response <- dz$y[keep] - r$mean
positive <- dz$w[keep] > 0 & dz$m[keep] > 0
pearson <- numeric(length(keep))
pearson[positive] <- sqrt(dz$w[keep][positive]) *
  response[positive] /
  sqrt(r$variance[positive])
expect_close(residuals(weighted, "response"), response)
expect_close(residuals(weighted, "pearson"), pearson)
expect_close(r$diagnostic_residuals(weighted$y, "pearson"), pearson)
expect_close(sum(residuals(weighted, "deviance")^2), deviance(weighted))

# A substituted response needs the same per-draw calculation as gratia.
changed <- weighted
changed$y <- numeric(length(weighted$y))
expect_close(residuals(changed), r$diagnostic_residuals(changed$y, "deviance"))
changed <- weighted
changed$zibb.deviance <- NULL
expect_close(residuals(changed), residuals(weighted))

p <- predict(fit, newdata = d[20:27, ], type = "response", se.fit = TRUE)
lp <- predict(fit, newdata = d[20:27, ], type = "link", se.fit = TRUE)
expect_close(
  p$fit,
  cbind(plogis(lp$fit[, 1L]), exp(lp$fit[, 2L]), plogis(lp$fit[, 3L]))
)
expect_close(
  p$se.fit,
  lp$se.fit *
    cbind(
      plogis(lp$fit[, 1L]) * plogis(-lp$fit[, 1L]),
      exp(lp$fit[, 2L]),
      plogis(lp$fit[, 3L]) * plogis(-lp$fit[, 3L])
    )
)

# Singleton trials cannot identify the beta-binomial precision.
single <- data.frame(y = rep(0:1, 10L))
err <- tryCatch(
  gam(
    list(cbind(y, 1 - y) ~ 1, ~1, ~1),
    data = single,
    family = family,
    method = "REML"
  ),
  error = identity
)
expect_inherits(err, "error")
expect_true(grepl(
  "singleton|at least two trials|identif",
  conditionMessage(err)
))

# Check the quantile residuals against each observation's CDF jump.
if (
  requireNamespace("gratia", quietly = TRUE) &&
    exists(
      "response_distribution",
      envir = asNamespace("gratia"),
      inherits = FALSE
    )
) {
  distribution <- fit$family$gratia_diagnostics(
    pars,
    fit$prior.weights,
    1,
    fit$y,
    fit$linear.predictors
  )
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 429)
  qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 429)
  expect_length(pit, n)
  expect_true(all(pit >= distribution$cdf_left(d$y) - 1e-10))
  expect_true(all(pit <= distribution$cdf(d$y) + 1e-10))
  expect_true(all(pit[d$y == 0] < distribution$cdf(0)[d$y == 0]))
  expect_close(qr, qnorm(pit))
  expect_inherits(
    gratia::qq_plot(
      fit,
      method = "simulate",
      type = "deviance",
      n_simulate = 3,
      seed = 429
    ),
    "ggplot"
  )
  expect_inherits(
    gratia::worm_plot(
      fit,
      method = "simulate",
      type = "pearson",
      n_simulate = 3,
      seed = 429
    ),
    "ggplot"
  )
  appraise <- gratia::appraise(
    fit,
    method = "simulate",
    type = "pearson",
    n_simulate = 3,
    seed = 429
  )
  expect_inherits(appraise, "patchwork")
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  tryCatch(print(appraise), finally = invisible(grDevices::dev.off()))
  expect_true(file.size(path) > 0)
  unlink(path)
  if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
    dh <- gratia::dharma_residuals(fit, n = 20, seed = 561)
    expect_length(dh, n)
    expect_true(all(dh >= 0 & dh <= 1))
  }
}
