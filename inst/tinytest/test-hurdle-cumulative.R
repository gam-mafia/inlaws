source("helpers.R", local = TRUE)
source("helpers-hurdle-cumulative.R", local = TRUE)

# A zero contributes only to the hurdle likelihood, so every mixed
# derivative involving the hurdle and a severity parameter must vanish.
derivatives <- getFromNamespace(".hurdle_cumulative_derivatives", "inlaws")
tri <- mgcv::trind.generator(4L)
packed <- function(result, term) {
  order <- length(term)
  if (order == 0L) {
    return(result$l0)
  }
  column <- if (order == 1L) {
    term
  } else {
    do.call("[", c(list(tri[[paste0("i", order)]]), as.list(term)))
  }
  result[[paste0("l", order)]][, column]
}

y <- c(0:4, 0L, 3L, 1L)
eta <- cbind(
  seq(-1.2, 1.4, length.out = length(y)),
  seq(0.9, -0.8, length.out = length(y)),
  log(0.92),
  log(1.15)
)
w <- c(0.5, 1.2, 0.9, 1.5, 0.75, 2, 0, 0)
step <- 2e-5
terms <- lapply(1:4, function(order) {
  indices <- as.matrix(expand.grid(rep(list(1:4), order)))
  indices[apply(indices, 1L, function(row) all(diff(row) >= 0)), , drop = FALSE]
})
for (link in names(inverse)) {
  family <- hurdle_cumulative(R = 5L, link = link)
  result <- derivatives(y, eta, w, family, order = 4L)
  expect_numeric_equal(
    result$l0,
    case_loglik(y, eta, w, link),
    tolerance = 1e-7,
    info = link
  )
  for (j in seq_len(ncol(eta))) {
    hi <- lo <- eta
    hi[, j] <- hi[, j] + step
    lo[, j] <- lo[, j] - step
    upper <- derivatives(y, hi, w, family, order = 3L)
    lower <- derivatives(y, lo, w, family, order = 3L)
    for (order in 1:4) {
      for (k in which(terms[[order]][, 1L] == j)) {
        term <- terms[[order]][k, ]
        actual <- packed(result, term)
        if (order == 1L) {
          difference <- (case_loglik(y, hi, w, link) -
            case_loglik(y, lo, w, link)) /
            (2 * step)
        } else {
          difference <- (packed(upper, term[-1L]) - packed(lower, term[-1L])) /
            (2 * step)
        }
        expect_numeric_equal(
          actual,
          difference,
          tolerance = 3e-05,
          info = paste("link", link, "j", j, "order", order, "k", k)
        )
        expect_true(
          all(actual[w == 0] == 0),
          info = paste("link", link, "j", j, "order", order, "k", k)
        )
        if (!2L %in% term) {
          expect_true(
            all(actual[y == 0] == 0),
            info = paste("link", link, "j", j, "order", order, "k", k)
          )
        }
        if (2L %in% term && any(term != 2L)) {
          expect_true(
            all(actual == 0),
            info = paste("link", link, "j", j, "order", order, "k", k)
          )
        }
      }
    }
  }
}

# Select both smooths by REML and compare single-row and batch predictions.
fit <- check_fit("REML")
prob <- fitted(fit)
prediction <- predict(fit, newdata = d[1:4, ], type = "response", se.fit = TRUE)
one <- predict(fit, newdata = d[1, ], type = "response", se.fit = TRUE)
expect_identical(dim(one$fit), c(1L, 5L))
expect_identical(dim(one$se.fit), c(1L, 5L))
expect_true(all(is.finite(prediction$se.fit) & prediction$se.fit >= 0))
expect_numeric_equal(one$fit, prob[1L, ], tolerance = 1e-7)
expect_numeric_equal(one$se.fit, prediction$se.fit[1L, ], tolerance = 1e-7)
expect_numeric_equal(prediction$fit, prob[1:4, ], tolerance = 1e-7)

# Fixed increments and the minimum category count exercise the two-predictor path.
fixed <- gam(
  forms,
  data = d,
  weights = w,
  family = hurdle_cumulative(theta = c(0.9, 1.1)),
  method = "REML"
)
e <- predict(fixed, type = "link")
expect_identical(dim(e), c(n, 2L))
expect_numeric_equal(
  fitted(fixed),
  category_probabilities(e, gaps = cbind(rep(0.9, n), 1.1)),
  tolerance = 1e-7
)
linear <- list(y ~ x + offset(os), ~ z + offset(oh))
binary <- transform(d, y = pmin(y, 2L))
three <- gam(
  linear,
  data = binary,
  weights = w,
  family = hurdle_cumulative(R = 3L),
  method = "REML"
)
hu <- glm(
  I(y == 0L) ~ z + offset(oh),
  data = binary,
  weights = w,
  family = binomial()
)
low <- glm(
  I(y == 1L) ~ x + offset(-1 - os),
  data = binary,
  subset = y > 0L,
  weights = w,
  family = binomial()
)
expect_numeric_equal(fitted(three)[, 1L], fitted(hu), tolerance = 1e-6)
expect_numeric_equal(
  fitted(three)[, 2L],
  (1 - fitted(hu)) * predict(low, newdata = binary, type = "response"),
  tolerance = 1e-6
)

# Weights, omitted rows, and fitted probabilities stay aligned.
changed <- d
changed$x[3L] <- NA_real_
changed$y[4L] <- NA_integer_
keep <- complete.cases(changed)
weighted <- gam(
  linear,
  data = changed,
  weights = w,
  na.action = na.exclude,
  family = hurdle_cumulative(R = 5L),
  method = "REML"
)
expanded <- changed[rep(which(keep), changed$w[keep]), ]
replicated <- gam(
  linear,
  data = expanded,
  family = hurdle_cumulative(R = 5L),
  method = "REML"
)
expect_numeric_equal(coef(weighted), coef(replicated), tolerance = 2e-06)
expect_numeric_equal(logLik(weighted), logLik(replicated), tolerance = 1e-7)
expect_identical(is.na(residuals(weighted, type = "response")), !keep)
expect_identical(is.na(fitted(weighted)[, 1L]), !keep)
expect_numeric_equal(
  fitted(weighted)[keep, , drop = FALSE],
  predict(replicated, newdata = changed[keep, ], type = "response"),
  tolerance = 1e-7
)
expect_error(gam(
  linear,
  data = transform(d, y = y + 0.2),
  family = hurdle_cumulative(R = 5L)
))
expect_error(gam(
  linear,
  data = transform(d, y = ordered(y)),
  family = hurdle_cumulative(R = 5L)
))
expect_error(hurdle_cumulative(R = 2L))
expect_error(hurdle_cumulative(R = 5L, theta = c(0.9, 0)))

# Check the CDF jump at zero and all positive grades, including left limits
# between grades. Moments and residuals use the complete category distribution.
f <- fit$family
dist <- f$gratia_diagnostics(prob, d$w, 1, d$y, predict(fit, type = "link"))
mean <- drop(prob %*% (0:4))
variance <- rowSums(prob * (outer(mean, 0:4, "-"))^2)
expect_numeric_equal(dist$mean, mean, tolerance = 1e-7)
expect_numeric_equal(dist$variance, variance, tolerance = 1e-7)
expect_true(all(dist$cdf_left(0) == 0))
expect_true(all(dist$cdf_left(0, log_p = TRUE) == -Inf))
expect_numeric_equal(dist$cdf(0), prob[, 1L], tolerance = 1e-7)
expect_numeric_equal(dist$cdf_left(0.5), prob[, 1L], tolerance = 1e-7)
expect_numeric_equal(
  dist$cdf_left(d$y),
  f$cdf(d$y - 1L, prob),
  tolerance = 1e-7
)
expect_numeric_equal(
  dist$cdf(d$y) - dist$cdf_left(d$y),
  prob[cbind(rows, d$y + 1L)],
  tolerance = 1e-7
)
expect_numeric_equal(
  exp(dist$cdf_left(d$y, log_p = TRUE, lower_tail = FALSE)),
  1 - dist$cdf_left(d$y),
  tolerance = 1e-7
)
expect_numeric_equal(
  residuals(fit, type = "response"),
  d$y - mean,
  tolerance = 1e-7
)
expect_numeric_equal(
  residuals(fit, type = "pearson"),
  sqrt(d$w) * (d$y - mean) / sqrt(variance),
  tolerance = 1e-7
)
expect_numeric_equal(
  dist$diagnostic_residuals(d$y, "pearson"),
  residuals(fit, type = "pearson"),
  tolerance = 1e-7
)
expect_numeric_equal(
  sum(residuals(fit, type = "deviance")^2),
  deviance(fit),
  tolerance = 1e-7
)
expect_numeric_equal(
  dist$log_lik(d$y),
  case_loglik(d$y, predict(fit, type = "link"), d$w),
  tolerance = 1e-7
)

p <- seq(0.01, 0.99, length.out = n)
q <- f$qf(p, prob)
expect_true(all(dist$cdf_left(q) < p & p <= dist$cdf(q)))
expect_true(all(f$qf(0, prob) == 0L))
expect_true(all(f$qf(1, prob) == 4L))
expect_numeric_equal(
  f$qf(log1p(-p), prob, lower.tail = FALSE, log.p = TRUE),
  q,
  tolerance = 1e-7
)
set.seed(865)
draw <- f$rd(prob[rep(1L, 16000L), , drop = FALSE])
expect_length(draw, 16000L)
expect_true(all(draw %in% 0:4))
expect_true(
  max(abs(tabulate(draw + 1L, 5L) / length(draw) - prob[1L, ])) < 0.02
)

# PIT residuals for a zero lie inside its probability mass. Quantile
# residuals use the same draw after the inverse-normal transform.
if (
  requireNamespace("gratia", quietly = TRUE) &&
    exists(
      "extend_family_distribution",
      envir = asNamespace("gratia"),
      inherits = FALSE
    )
) {
  fitted_weighted <- fitted(weighted)[keep, , drop = FALSE]
  pit <- gratia::quantile_residuals(weighted, type = "pit", seed = 31)
  quantile <- gratia::quantile_residuals(weighted, type = "quantile", seed = 31)
  expect_identical(is.na(pit), !keep)
  expect_identical(is.na(quantile), !keep)
  expect_numeric_equal(quantile[keep], qnorm(pit[keep]), tolerance = 1e-7)
  observed <- changed$y[keep]
  lower <- weighted$family$cdf(observed - 1L, fitted_weighted)
  upper <- weighted$family$cdf(observed, fitted_weighted)
  expect_true(all(pit[keep] > lower & pit[keep] < upper))
  expect_true(all(
    pit[keep][observed == 0L] < fitted_weighted[observed == 0L, 1L]
  ))

  appraisal <- gratia::appraise(
    fit,
    type = "quantile",
    ppcheck = TRUE,
    n_ppc = 15L,
    seed = 31
  )
  # The posterior predictive path supplies one natural parameter per linear
  # predictor in gratia 0.12.1. Its draws must still cover the full category law.
  check_ppc <- function(ppc, model) {
    simulated <- ppc$data$.response[ppc$data$.draw > 0L]
    expect_length(simulated, 15L * n)
    expect_true(all(simulated %in% 0:4))
    frequencies <- tabulate(simulated + 1L, 5L) / length(simulated)
    expect_true(max(abs(frequencies - colMeans(fitted(model)))) < 0.05)
  }
  check_ppc(appraisal[[3L]], fit)
  check_ppc(gratia::posterior_predictive_plot(fixed, n = 15L, seed = 31), fixed)
  check_plot(appraisal)
  if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
    dharma <- gratia::dharma_residuals(weighted, n = 25L, seed = 12)
    expect_identical(is.na(dharma), !keep)
    expect_true(all(dharma[keep] >= 0 & dharma[keep] <= 1))
  }
}
