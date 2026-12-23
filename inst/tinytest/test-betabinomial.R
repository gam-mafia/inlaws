source("helpers.R", local = TRUE)
source("helpers-betabinomial.R", local = TRUE)

expect_identical(betabinomial, beta_binomial)
expect_identical(family$family, "betabinomial")

# Estimate separate smooths for the success probability and precision.
counts_fit <- gam(form, data = d, family = family, method = "REML")
expect_true(counts_fit$outer.info$conv == "full convergence")
expect_true(all(is.finite(counts_fit$Vp)))
expect_true(counts_fit$method == "REML")
expect_length(counts_fit$y, n)
expect_true(sqrt(mean((counts_fit$fitted.values[, 1] - d$mu)^2)) < 0.08)
expect_true(
  sqrt(mean((log(counts_fit$fitted.values[, 2]) - log(d$phi))^2)) < 0.5
)
expect_true(is.null(family$trials)) # fitting does not mutate the supplied family

# Compare trial counts, deviance and predictions under both encodings.
proportions_fit <- gam(
  propform,
  data = d,
  weights = m,
  family = family,
  method = "REML"
)
expect_max_error(coef(counts_fit), coef(proportions_fit), tolerance = 1e-7)
expect_max_error(counts_fit$prior.weights, rep(1, n), tolerance = 1e-6)
expect_max_error(proportions_fit$prior.weights, rep(1, n), tolerance = 1e-6)
expect_max_error(counts_fit$family$trials, d$m, tolerance = 1e-6)
expect_max_error(proportions_fit$family$trials, d$m, tolerance = 1e-6)
expect_max_error(
  proportions_fit$deviance,
  counts_fit$deviance,
  tolerance = 1e-6
)
expect_max_error(
  proportions_fit$null.deviance,
  counts_fit$null.deviance,
  tolerance = 1e-6
)

# Transform the predicted probability with the logistic function and
# precision with exp. Each derivative scales its own link standard error.
response <- predict(
  counts_fit,
  newdata = d[1:8, ],
  type = "response",
  se.fit = TRUE
)
link <- predict(counts_fit, newdata = d[1:8, ], type = "link", se.fit = TRUE)
expect_max_error(response$fit[, 1], plogis(link$fit[, 1]), tolerance = 1e-6)
expect_max_error(response$fit[, 2], exp(link$fit[, 2]), tolerance = 1e-6)
expect_max_error(
  response$se.fit[, 1],
  link$se.fit[, 1] * plogis(link$fit[, 1]) * plogis(-link$fit[, 1]),
  tolerance = 1e-6
)
expect_max_error(
  response$se.fit[, 2],
  link$se.fit[, 2] * response$fit[, 2],
  tolerance = 1e-6
)
expect_max_error(
  residuals(counts_fit, type = "response"),
  d$y - d$m * counts_fit$fitted.values[, 1],
  tolerance = 1e-6
)
expect_max_error(
  sum(residuals(counts_fit, type = "deviance")^2),
  counts_fit$deviance,
  tolerance = 1e-6
)
expect_true(all(is.finite(residuals(counts_fit, type = "pearson"))))

# A changed trial total or fitted parameter invalidates the row deviances
# even if the original response is retained. The NCV jackknife supplies
# held-out fitted values before the cache exists.
changed <- counts_fit
changed$family$trials <- d$m + 1L
diagnostic <- family$gratia_diagnostics(
  fitted(changed), 1, 1, cbind(d$y, d$m + 1L - d$y), NULL
)
expect_numeric_equal(residuals(changed), diagnostic$diagnostic_residuals(d$y, "deviance"), 1e-7)
changed <- counts_fit
changed$fitted.values[, 1] <- 0.35
diagnostic <- counts_fit$family$gratia_diagnostics(fitted(changed), 1, 1, d$y, NULL)
reference <- diagnostic$diagnostic_residuals(d$y, "deviance")
expect_numeric_equal(residuals(changed), reference, 1e-7)
changed$bb.deviance <- NULL
expect_numeric_equal(residuals(changed), reference, 1e-7)

# Verify the conditional saturated optimum independently over a wider interval.
sat <- getFromNamespace(".bb_saturated", "inlaws")
# Repeated groups share a scalar optimisation only if count, total and
# precision all match. Restore the original order, including empty groups.
hits <- c(3, 0, 3, 1, 3, 3, 1, 3)
total <- c(10, 0, 12, 150, 10, 10, 150, 12)
lp <- log(c(2, 1, 2, 3, 5, 2, 3, 2))
separate <- vapply(seq_along(hits), function(i)
  sat(hits[i], total[i], lp[i]), numeric(1))
expect_identical(sat(hits, total, lp), separate)
expect_identical(sat(numeric(), numeric(), numeric()), numeric())
for (i in 1:8) {
  if (d$y[i] %in% c(0, d$m[i])) {
    next
  }
  phi <- counts_fit$fitted.values[i, 2]
  objective <- function(p) {
    lchoose(d$m[i], d$y[i]) +
      lbeta(d$y[i] + p * phi, d$m[i] - d$y[i] + (1 - p) * phi) -
      lbeta(p * phi, (1 - p) * phi)
  }
  expect_max_error(
    sat(d$y[i], d$m[i], log(phi)),
    optimize(
      objective,
      c(1e-9, 1 - 1e-9),
      maximum = TRUE,
      tol = 1e-10
    )$objective,
    tolerance = 1e-6,
    info = paste("index", i)
  )
}

# Case weights equal replication for an unpenalized model.
d$w <- sample(0:3, n, TRUE)
weighted <- gam(
  list(cbind(y, m - y) ~ x, ~z),
  data = d,
  weights = w,
  family = family,
  method = "REML"
)
dr <- d[rep(seq_len(n), d$w), ]
replicated <- gam(
  list(cbind(y, m - y) ~ x, ~z),
  data = dr,
  family = family,
  method = "REML"
)
expect_max_error(coef(weighted), coef(replicated), tolerance = 1e-6)
expect_max_error(weighted$l, replicated$l, tolerance = 1e-6)

# Independent likelihood optimization for the unpenalized fit.
objective <- function(b) {
  mu <- plogis(b[1] + b[2] * d$x)
  phi <- exp(b[3] + b[4] * d$z)
  -sum(
    d$w *
      (lchoose(d$m, d$y) +
        lbeta(d$y + mu * phi, d$m - d$y + (1 - mu) * phi) -
        lbeta(mu * phi, (1 - mu) * phi))
  )
}
opt <- optim(
  c(0, 0, 1, 0),
  objective,
  method = "BFGS",
  control = list(reltol = 1e-11)
)
expect_true(opt$convergence == 0L)
expect_max_error(opt$par, coef(weighted), tolerance = 1e-4)

# Missing values, zero weights and zero trials preserve response alignment.
dz <- d
dz$y[1:3] <- 0
dz$m[1:3] <- dz$y[1:3]
dz$x[4] <- NA
dz$w[5] <- 0
with_zeros <- gam(
  form,
  data = dz,
  weights = w,
  family = family,
  method = "REML"
)
expect_max_error(with_zeros$family$trials, dz$m[-4], tolerance = 1e-6)
expect_max_error(with_zeros$prior.weights, dz$w[-4], tolerance = 1e-6)
expect_true(all(with_zeros$bb.deviance[1:3] == 0))
expect_true(all(is.finite(residuals(with_zeros, type = "pearson"))))

# Same data without zero-information rows, with fixed smoothing parameters.
without_zeros <- gam(
  form,
  data = dz[dz$m > 0 & dz$w > 0 & !is.na(dz$x), ],
  weights = w,
  family = family,
  method = "REML",
  sp = with_zeros$sp
)
expect_max_error(
  predict(with_zeros, newdata = d, type = "response"),
  predict(without_zeros, newdata = d, type = "response"),
  tolerance = 0.01
)

expect_error(beta_binomial(c("probit", "log")), "requires links")
expect_error(
  gam(
    list(cbind(y, 1 - y) ~ 1, ~1),
    data = data.frame(y = c(0, 1)),
    family = family,
    method = "REML"
  ),
  "at least two trials"
)
for (yy in c(0, 10)) {
  expect_error(
    gam(
      list(cbind(y, 10 - y) ~ 1, ~1),
      data = data.frame(y = rep(yy, 10)),
      family = family,
      method = "REML"
    ),
    "all-failure or all-success"
  )
}
expect_error(
  gam(
    list(y ~ 1, ~1),
    data = data.frame(y = c(0.2, 0.35)),
    weights = c(3, 4),
    family = family,
    method = "REML"
  ),
  "implied successes"
)
expect_error(
  gam(
    list(cbind(y, 10 - y) ~ 1, ~1),
    data = data.frame(y = c(1.5, 3)),
    family = family,
    method = "REML"
  ),
  "integer counts"
)
expect_error(
  gam(form, data = d, weights = rep(-1, n), family = family, method = "REML"),
  "negative"
)
expect_error(bam(form, data = d, family = family), "general families")

# Warn about weakly identified precision near the binomial boundary.
bound <- data.frame(y = rep(c(4, 5, 6, 5), 30))
expect_warning(
  gam(
    list(cbind(y, 10 - y) ~ 1, ~1),
    data = bound,
    family = family,
    method = "REML"
  ),
  "precision is weakly identified",
  strict = TRUE
)
