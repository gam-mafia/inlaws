source("helpers-adjacent-category.R", local = TRUE)

# A location increase moves mass towards higher categories. Extreme
# adjacent odds must still yield valid log probabilities.
design <- getFromNamespace(".acat_design", "inlaws")(R)
derivatives <- getFromNamespace(".acat_derivatives", "inlaws")
log_prob <- getFromNamespace(".acat_log_prob", "inlaws")
tri <- mgcv::trind.generator(R - 1L)
eta <- rbind(
  c(-0.8, 0.7, -0.3),
  c(0.25, -0.7, 0.5),
  c(0.7, 1.1, -0.9),
  c(1, 0.4, 0.2)
)
y <- c(1L, 4L, 2L, 3L)
w <- c(0, 0.65, 1, 2.3)
p <- probability(eta)
expect_close(exp(log_prob(eta, design)), p)
expect_close(rowSums(p), rep(1, nrow(eta)))
shifted <- eta
shifted[, 1L] <- shifted[, 1L] + 0.25
for (k in seq_len(R - 1L)) {
  expect_true(
    all(
      rowSums(probability(shifted)[, seq_len(k), drop = FALSE]) <
        rowSums(p[, seq_len(k), drop = FALSE])
    ),
    info = paste("k", k)
  )
}
expect_close(
  log_prob(matrix(c(900, 0, 0), 1L), design),
  c(-2700, -1800, -900, 0)
)
extreme_mass <- c(1, exp(1), 0, exp(3))
expect_close(
  exp(log_prob(matrix(c(1, 1e308, -1e308), 1L), design)),
  extreme_mass / sum(extreme_mass)
)

# Differentiate only the independent scalar likelihood, including mixed partials
# of every order. Richardson extrapolation reduces finite-difference bias.
finite_difference <- function(eta, variables, h) {
  if (!length(variables)) {
    return(w * observed_log_prob(y, eta))
  }
  step <- eta * 0
  step[, variables[1L]] <- h
  (finite_difference(eta + step, variables[-1L], h) -
    finite_difference(eta - step, variables[-1L], h)) /
    (2 * h)
}

exact <- derivatives(y, eta, w, design, tri, 4L)
expect_close(exact$l0, w * observed_log_prob(y, eta))
expect_close(exact$l, sum(exact$l0))
for (order in 1:4) {
  combinations <- expand.grid(rep(list(seq_len(R - 1L)), order))
  columns <- if (order == 1L) {
    seq_len(R - 1L)
  } else {
    tri[[paste0("i", order, "r")]]
  }
  for (column in seq_along(columns)) {
    variables <- as.integer(combinations[columns[column], ])
    coarse <- finite_difference(eta, variables, 0.012)
    fine <- finite_difference(eta, variables, 0.006)
    expect_close(
      exact[[paste0("l", order)]][, column],
      (4 * fine - coarse) / 3,
      5e-6,
      info = paste("order", order, "column", column)
    )
  }
}

# Compare both limits of the discrete CDF with the category probabilities.
distribution <- family$gratia_diagnostics(eta, w, 1, y, eta)
for (k in seq_len(R)) {
  lower <- rowSums(p[, seq_len(k - 1L), drop = FALSE])
  upper <- lower + p[, k]
  expect_close(distribution$cdf_left(k), lower, info = paste("k", k))
  expect_close(distribution$cdf(k), upper, info = paste("k", k))
  expect_close(distribution$cdf_left(k + .5), upper, info = paste("k", k))
  expect_close(
    exp(distribution$cdf_left(k, log_p = TRUE, lower_tail = FALSE)),
    1 - lower,
    info = paste("k", k)
  )
}
expect_close(distribution$mean, drop(p %*% seq_len(R)))
expect_close(
  distribution$variance,
  rowSums(
    p *
      sweep(
        matrix(rep(seq_len(R), each = nrow(p)), nrow(p)),
        1L,
        distribution$mean
      )^2
  )
)
quantile_prob <- distribution$cdf_left(y) + p[cbind(seq_along(y), y)] * 0.7
expect_close(distribution$qf(quantile_prob), y)
expect_close(
  distribution$qf(log1p(-quantile_prob), log_p = TRUE, lower_tail = FALSE),
  y
)
extreme <- family$gratia_diagnostics(matrix(c(900, 0, 0), 1L), 1, 1, 4L, NULL)
expect_close(extreme$cdf_left(4, log_p = TRUE), -900)
expect_true(extreme$cdf_left(1) == 0)
expect_true(extreme$cdf(4) == 1)
set.seed(8353)
draw <- replicate(3000L, distribution$rd())
expect_true(all(draw %in% seq_len(R)))
for (k in seq_len(R)) {
  expect_close(rowMeans(draw == k), p[, k], .035, info = paste("category", k))
}

# Propagate the uncertainty in a REML fit to all four probabilities.
fit <- check_fit("REML")
p <- probability(fitted(fit))
pr <- predict(fit, type = "response", se.fit = TRUE)
expect_identical(dim(pr$fit), c(n, R))
expect_identical(dim(pr$se.fit), c(n, R))
expect_true(all(is.finite(pr$se.fit) & pr$se.fit > 0))
expect_close(pr$fit, p)
expect_close(predict(fit, newdata = d[1:3, ], type = "response"), p[1:3, ])
expect_close(
  predict(fit, newdata = d[1L, ], type = "response", se.fit = TRUE)$se.fit,
  pr$se.fit[1L, ]
)
expect_close(sum(residuals(fit)^2), -2 * as.numeric(logLik(fit)))

# Reconstruct the Laplace score using a numerical coefficient Hessian and
# independently propagate coefficient uncertainty to category probabilities.
setup <- gam(formula, data = d, weights = w, family = family, fit = FALSE)
X <- predict(fit, type = "lpmatrix")
columns <- attr(X, "lpi")
offset <- as.matrix(d[c("a", "b", "c")])
predict_at <- function(beta) {
  vapply(
    columns,
    function(j) drop(X[, j, drop = FALSE] %*% beta[j]),
    numeric(n)
  ) +
    offset
}
beta <- coef(fit)
expect_close(predict_at(beta), fitted(fit))
objective <- function(beta) -sum(d$w * observed_log_prob(d$y, predict_at(beta)))
H <- optimHess(beta, objective)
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
log_det_H <- 2 * sum(log(diag(chol(S + H))))
penalty <- drop(crossprod(beta, S %*% beta))
expected <- objective(beta) +
  (penalty + log_det_H - log_det_S - (ncol(X) - rank) * log(2 * pi)) / 2
expect_close(as.numeric(fit$gcv.ubre), expected, 2e-7)
gradient <- vapply(
  seq_along(beta),
  function(j) {
    step <- numeric(length(beta))
    h <- step[j] <- 1e-5
    (probability(predict_at(beta + step))[1L, ] -
      probability(predict_at(beta - step))[1L, ]) /
      (2 * h)
  },
  numeric(R)
)
expect_close(pr$se.fit[1L, ], sqrt(diag(gradient %*% fit$Vp %*% t(gradient))))

# The two-category model reduces to binomial logistic regression. Check
# omitted rows, offset handling, and prior weights through normal fit calls.
d$binary <- 1L + as.integer(d$y >= 3L)
d$binary[2L] <- NA_integer_
d$a[7L] <- NA_real_
d$w <- 4 * d$w
binary_family <- adjacent_category(2L)
binary_formula <- binary ~ x + offset(a)
expect_identical(
  adjacent_category_formula(binary_formula, binary_family),
  binary_formula
)
expect_identical(
  adjacent_category_formula(binary_formula, binary_family, list()),
  binary_formula
)
binary <- gam(
  binary_formula,
  data = d,
  weights = w,
  family = binary_family,
  method = "REML",
  na.action = na.exclude
)
reference <- glm(
  I(binary == 2L) ~ x + offset(a),
  data = d,
  weights = w,
  family = binomial(),
  na.action = na.exclude
)
expect_close(coef(binary), coef(reference), 1e-6)
prediction <- predict(binary, type = "response")
expect_identical(unname(which(is.na(prediction[, 1L]))), c(2L, 7L))
expect_close(prediction[-c(2L, 7L), 2L], reference$fitted.values)
expect_close(
  as.numeric(logLik(binary)),
  sum(
    binary$prior.weights *
      dbinom(binary$y - 1L, 1, plogis(binary$fitted.values), log = TRUE)
  )
)

# gam's separate offset applies to the fitted location only, while formula
# offsets enter all relevant predictors in both fitting and prediction.
off_data <- d[!is.na(d$a), ]
off_data$extra <- 0.15 * off_data$x
off_fit <- gam(
  list(y ~ x + offset(a), ~ z + offset(b), ~ offset(c)),
  data = off_data,
  weights = w,
  offset = extra,
  family = family,
  method = "REML"
)
off_link <- predict(off_fit, newdata = off_data, type = "link")
off_link[, 1L] <- off_link[, 1L] + off_data$extra
expect_close(off_link, fitted(off_fit))
expect_close(
  as.numeric(logLik(off_fit)),
  sum(off_data$w * observed_log_prob(off_data$y, off_link))
)
null_fit <- gam(
  list(y ~ offset(a), ~ offset(b), ~ offset(c)),
  data = off_data,
  weights = w,
  offset = extra,
  family = family,
  method = "REML"
)
expect_close(off_fit$null.deviance, -2 * as.numeric(logLik(null_fit)))

# The fitted discrete CDF bounds each randomised PIT value. The binary
# model must restore missing values in the original row positions.
if (
  requireNamespace("gratia", quietly = TRUE) &&
    utils::packageVersion("gratia") >= "0.12.1"
) {
  distribution <- fit$family$gratia_diagnostics(
    fitted(fit),
    fit$prior.weights,
    1,
    fit$y,
    fit$linear.predictors
  )
  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 732)
  qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 732)
  expect_length(pit, n)
  expect_true(all(pit > distribution$cdf_left(fit$y)))
  expect_true(all(pit < distribution$cdf(fit$y)))
  expect_close(qr, qnorm(pit))
  binary_pit <- gratia::quantile_residuals(binary, type = "pit", seed = 732)
  expect_length(binary_pit, n)
  expect_identical(unname(which(is.na(binary_pit))), c(2L, 7L))
  appraisals <- list(
    quantile = gratia::appraise(fit, type = "quantile", seed = 732),
    pearson = gratia::appraise(
      fit,
      method = "simulate",
      type = "pearson",
      n_simulate = 5L,
      seed = 732
    )
  )
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path, width = 8, height = 6)
  tryCatch(
    for (style in names(appraisals)) {
      appraisal <- appraisals[[style]]
      expect_inherits(appraisal, "patchwork", info = style)
      print(appraisal)
    },
    finally = invisible(grDevices::dev.off())
  )
  expect_true(file.size(path) > 0)
  unlink(path)
}
