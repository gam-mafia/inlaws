source("helpers.R", local = TRUE)
source("helpers-hurdle-positive.R", local = TRUE)

# Compare derivatives up to fourth order with numeric differences.
# Extreme predictors occur only on zero-weight observations.
evaluate <- getFromNamespace(".hurdle_positive_derivatives", "inlaws")
tri <- mgcv::trind.generator(3)
packed <- function(result, term) {
  k <- length(term)
  if (k == 0L) {
    return(result$l0)
  }
  column <- if (k == 1L) {
    term
  } else {
    do.call("[", c(list(tri[[paste0("i", k)]]), as.list(term)))
  }
  result[[paste0("l", k)]][, column]
}

check_derivatives <- function(case, distribution) {
  y <- c(0, 0.6, 1.7, 0, 0.8)
  w <- c(1.6, 0.75, 2, 0, 0)
  eta <- cbind(
    c(0, -0.1, 0.6, -Inf, -Inf),
    c(-1, -0.7, -0.5, -Inf, -Inf),
    c(0.4, -0.6, 0.1, -Inf, -Inf)
  )
  if (distribution == "gamma") {
    eta[2L, 2L] <- -3.1
  }
  result <- evaluate(y, eta, w, distribution, order = 4L)
  active <- w > 0
  positive <- active & y > 0
  expected <- numeric(length(y))
  expected[active] <- dbinom(
    y[active] == 0,
    1,
    plogis(eta[active, 3L]),
    log = TRUE
  )
  expected[positive] <- expected[positive] +
    case$density(y[positive], exp(eta[positive, 1L]), exp(eta[positive, 2L]))
  expect_numeric_equal(result$l0, w * expected, tolerance = 1e-6)

  # A saturated zero-probability predictor still contributes a small score.
  almost_certain_zero <- evaluate(
    0,
    matrix(c(-Inf, -Inf, 50), 1L),
    1,
    distribution,
    order = 1L
  )
  expect_true(almost_certain_zero$l0 < 0)
  expect_true(almost_certain_zero$l1[1L, 3L] > 0)

  # Check the packed derivatives and exact separation of the two likelihoods.
  step <- 2e-5
  for (predictor in 1:3) {
    up <- down <- eta
    up[, predictor] <- up[, predictor] + step
    down[, predictor] <- down[, predictor] - step
    upper <- evaluate(y, up, w, distribution, order = 3L)
    lower <- evaluate(y, down, w, distribution, order = 3L)
    for (order in 1:4) {
      for (gate in 0:order) {
        for (dispersion in 0:(order - gate)) {
          term <- rep(1:3, c(order - gate - dispersion, dispersion, gate))
          if (term[1L] != predictor) {
            next
          }
          actual <- packed(result, term)
          difference <- (packed(upper, term[-1L]) - packed(lower, term[-1L])) /
            (2 * step)
          expect_numeric_equal(
            actual,
            difference,
            tolerance = 3e-05,
            info = paste("order", order)
          )
          expect_true(all(actual[!active] == 0), info = paste("order", order))
          if (gate == 0L) {
            expect_true(all(actual[y == 0] == 0), info = paste("order", order))
          }
          if (gate > 0L && gate < order) {
            expect_true(all(actual == 0), info = paste("order", order))
          }
        }
      }
    }
  }
}

has_gratia_factory <- requireNamespace("gratia", quietly = TRUE) &&
  exists(
    "extend_family_distribution",
    envir = asNamespace("gratia"),
    inherits = FALSE
  )

for (parameter in names(cases)) {
  case <- cases[[parameter]]
  fam <- case$family()
  columns <- c("mu", parameter, "p0", "mean")
  check_derivatives(case, if (parameter == "phi") "gamma" else "lognormal")

  set.seed(231)
  # The response law has an atom at zero and a continuous positive component.
  atom <- 0.375
  pars <- matrix(
    c(2, 0.45, atom, (1 - atom) * 2),
    1L,
    dimnames = list(NULL, columns)
  )
  q <- c(-Inf, -1, 0, 0.5, 2, Inf)
  grid <- pars[rep(1L, length(q)), , drop = FALSE]
  expected <- ifelse(q < 0, 0, atom + (1 - atom) * case$cdf(q, 2, 0.45))
  expect_numeric_equal(
    fam$cdf(q, grid),
    expected,
    tolerance = 1e-6,
    info = parameter
  )
  expect_numeric_equal(
    fam$cdf(q, pars[, 1:3, drop = FALSE]),
    expected,
    tolerance = 1e-6,
    info = parameter
  )
  expect_numeric_equal(
    fam$cdf(q, grid, lower.tail = FALSE),
    1 - expected,
    tolerance = 1e-6,
    info = parameter
  )
  expect_numeric_equal(
    fam$cdf(q, grid, logp = TRUE),
    log(expected),
    tolerance = 1e-6,
    info = parameter
  )
  expect_numeric_equal(
    fam$cdf(q, grid, wt = 2, scale = 0.2),
    expected,
    tolerance = 1e-6,
    info = parameter
  )
  expect_true(fam$qf(0, pars) == 0, info = parameter)
  expect_true(fam$qf(atom, pars) == 0, info = parameter)
  expect_true(is.infinite(fam$qf(1, pars)), info = parameter)
  expect_true(fam$qf(1 - atom, pars, lower.tail = FALSE) == 0, info = parameter)
  expect_true(fam$qf(log(atom), pars, log.p = TRUE) == 0, info = parameter)
  expect_true(
    fam$qf(log1p(-atom), pars, lower.tail = FALSE, log.p = TRUE) == 0,
    info = parameter
  )

  # A tiny upper-tail probability is lost by forming 1 - p, and exp(-800)
  # underflows. Both routes should still return usable, positive quantiles.
  upper <- fam$qf(1e-25, pars, lower.tail = FALSE)
  expect_true(is.finite(upper), info = parameter)
  expect_true(upper > 0, info = parameter)
  expect_numeric_equal(
    fam$cdf(upper, pars, lower.tail = FALSE, logp = TRUE),
    log(1e-25),
    tolerance = 1e-6,
    info = parameter
  )
  for (log_prob in c(log(1e-25), -800)) {
    quantile <- fam$qf(log_prob, pars, lower.tail = FALSE, log.p = TRUE)
    expect_true(is.finite(quantile), info = parameter)
    expect_true(quantile > 0, info = parameter)
    expect_numeric_equal(
      fam$cdf(quantile, pars, lower.tail = FALSE, logp = TRUE),
      log_prob,
      tolerance = 2e-07,
      info = parameter
    )
  }
  expect_numeric_equal(
    fam$cdf(fam$qf(0.8, pars), pars),
    0.8,
    tolerance = 1e-6,
    info = parameter
  )
  extreme <- matrix(c(1, if (parameter == "phi") 1e6 else 100, 0), 1L)
  expect_true(fam$qf(0.5, extreme) > 0, info = parameter)
  expect_true(
    all(fam$rd(extreme[rep(1L, 10L), , drop = FALSE]) > 0),
    info = parameter
  )
  all_zero <- pars
  all_zero[, 3:4] <- c(1, 0)
  expect_true(fam$qf(1, all_zero) == 0, info = parameter)
  expect_true(fam$cdf(0, all_zero) == 1, info = parameter)
  expect_true(fam$cdf(0, all_zero, lower.tail = FALSE) == 0, info = parameter)
  expect_true(fam$rd(all_zero) == 0, info = parameter)
  expect_true(is.na(fam$cdf(NA_real_, pars)), info = parameter)
  expect_true(is.na(fam$qf(NA_real_, pars)), info = parameter)

  diagnostics <- fam$gratia_diagnostics(pars, 1, 1, 0, NULL)
  expected_var <- (1 - atom) * (case$variance(2, 0.45) + atom * 2^2)
  expect_numeric_equal(
    diagnostics$mean,
    (1 - atom) * 2,
    tolerance = 1e-6,
    info = parameter
  )
  expect_numeric_equal(
    diagnostics$variance,
    expected_var,
    tolerance = 1e-6,
    info = parameter
  )
  expect_true(diagnostics$cdf_left(0) == 0, info = parameter)
  expect_true(diagnostics$cdf(0) == atom, info = parameter)
  expect_true(
    diagnostics$cdf_left(0, lower_tail = FALSE) == 1,
    info = parameter
  )
  expect_numeric_equal(
    diagnostics$cdf_left(0.5),
    diagnostics$cdf(0.5),
    tolerance = 1e-6,
    info = parameter
  )
  sim <- fam$rd(pars[rep(1L, 12000L), , drop = FALSE])
  expect_length(sim, 12000L, info = parameter)
  expect_true(all(is.finite(sim)), info = parameter)
  expect_true(all(sim >= 0), info = parameter)
  expect_true(abs(mean(sim == 0) - atom) < 0.025, info = parameter)
  expect_true(abs(mean(sim) - (1 - atom) * 2) < 0.08, info = parameter)

  # Fit a weighted linear predictor for each parameter. Missing responses
  # and offsets should give missing predictions in the original row order.
  dat <- simulate_hurdle(case)
  n <- nrow(dat)
  keep <- complete.cases(dat)
  observed <- dat[keep, , drop = FALSE]
  expect_true(any(observed$y == 0), info = parameter)
  expect_true(any(observed$y > 0), info = parameter)
  fit <- mgcv::gam(
    forms,
    data = dat,
    weights = weight,
    family = fam,
    method = "REML",
    na.action = na.exclude
  )
  pred <- predict(fit, type = "response")
  fitted_observed <- predict(fit, newdata = observed, type = "response")
  lp <- predict(fit, newdata = observed, type = "link")
  expect_identical(dim(pred), c(n, 4L), info = parameter)
  expect_true(all(is.na(pred[!keep, ])), info = parameter)
  expect_identical(colnames(fit$fitted.values), columns, info = parameter)
  expect_true(all(is.finite(coef(fit))), info = parameter)
  expect_numeric_equal(
    fitted_observed,
    fit$fitted.values,
    tolerance = 1e-6,
    info = parameter
  )
  expect_numeric_equal(
    fitted_observed,
    cbind(
      exp(lp[, 1L]),
      exp(lp[, 2L]),
      plogis(lp[, 3L]),
      exp(lp[, 1L]) * plogis(-lp[, 3L])
    ),
    tolerance = 1e-6,
    info = parameter
  )

  # The marginal mean combines the zero probability with the conditional
  # mean. Propagate their coefficient covariance through both derivatives.
  prediction <- predict(
    fit,
    newdata = observed,
    type = "response",
    se.fit = TRUE
  )
  link_se <- predict(
    fit,
    newdata = observed,
    type = "link",
    se.fit = TRUE
  )$se.fit
  slope <- cbind(fitted_observed[, 1:2], plogis(lp[, 3L]) * plogis(-lp[, 3L]))
  expect_numeric_equal(
    prediction$fit,
    fitted_observed,
    tolerance = 1e-6,
    info = parameter
  )
  expect_numeric_equal(
    prediction$se.fit[, 1:3],
    slope * link_se,
    tolerance = 1e-6,
    info = parameter
  )
  X <- predict(fit, newdata = observed, type = "lpmatrix")
  indices <- attr(X, "lpi")
  jacobian <- X
  jacobian[, indices[[1L]]] <- X[, indices[[1L]]] * fitted_observed[, 4L]
  jacobian[, indices[[2L]]] <- 0
  jacobian[, indices[[3L]]] <- -X[, indices[[3L]]] *
    fitted_observed[, 4L] *
    fitted_observed[, 3L]
  expect_numeric_equal(
    prediction$se.fit[, 4L],
    sqrt(rowSums((jacobian %*% fit$Vp) * jacobian)),
    tolerance = 1e-6,
    info = parameter
  )
  one <- predict(
    fit,
    newdata = observed[1L, , drop = FALSE],
    type = "response",
    se.fit = TRUE
  )
  expect_identical(dim(one$fit), c(1L, 4L), info = parameter)
  expect_identical(dim(one$se.fit), c(1L, 4L), info = parameter)

  # When predictors are disjoint, this likelihood reduces to a Bernoulli GAM
  # and a GAM for the exact positive observations.
  observed$is_zero <- observed$y == 0
  occurrence <- mgcv::gam(
    is_zero ~ z + offset(zero_offset),
    data = observed,
    weights = weight,
    family = binomial(),
    method = "REML"
  )
  positive <- mgcv::gam(
    forms[1:2],
    data = observed[!observed$is_zero, ],
    weights = weight,
    family = case$positive(),
    method = "REML"
  )
  expect_numeric_equal(
    fitted_observed[, 1:2],
    predict(positive, newdata = observed, type = "response"),
    tolerance = 2e-05,
    info = parameter
  )
  expect_numeric_equal(
    fitted_observed[, 3L],
    predict(occurrence, type = "response"),
    tolerance = 2e-05,
    info = parameter
  )

  check_log_likelihood(fit, observed, case)

  mean <- fitted_observed[, 4L]
  variance <- (1 - fitted_observed[, 3L]) *
    (case$variance(fitted_observed[, 1L], fitted_observed[, 2L]) +
      fitted_observed[, 3L] * fitted_observed[, 1L]^2)
  expect_numeric_equal(
    residuals(fit, type = "response")[keep],
    observed$y - mean,
    tolerance = 1e-6,
    info = parameter
  )
  expect_numeric_equal(
    residuals(fit, type = "pearson")[keep],
    sqrt(observed$weight) * (observed$y - mean) / sqrt(variance),
    tolerance = 1e-6,
    info = parameter
  )
  expect_true(all(is.finite(residuals(fit)[keep])), info = parameter)
  expect_true(is.finite(fit$null.deviance), info = parameter)
  expect_true(fit$null.deviance > deviance(fit), info = parameter)

  if (has_gratia_factory) {
    pit <- gratia::quantile_residuals(fit, type = "pit", seed = 31)
    qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 31)
    expect_identical(is.na(pit), !keep, info = parameter)
    expect_identical(is.na(qr), !keep, info = parameter)
    expect_numeric_equal(
      qr[keep],
      qnorm(pit[keep]),
      tolerance = 1e-10,
      info = parameter
    )
    zeros <- observed$y == 0
    at_zeros <- pit[keep][zeros]
    expect_true(
      all(at_zeros > 0 & at_zeros < fitted_observed[zeros, 3L]),
      info = parameter
    )
    positive_pit <- fam$cdf(
      observed$y[!zeros],
      fitted_observed[!zeros, , drop = FALSE]
    )
    expect_numeric_equal(
      pit[keep][!zeros],
      positive_pit,
      tolerance = 1e-10,
      info = parameter
    )

    appraisal <- gratia::appraise(
      fit,
      method = "simulate",
      n_simulate = 4,
      seed = 31
    )
    worm <- gratia::worm_plot(
      fit,
      type = "pearson",
      method = "simulate",
      n_simulate = 4,
      seed = 31
    )
    expect_inherits(appraisal, "patchwork", info = parameter)
    expect_inherits(worm, "ggplot", info = parameter)
    if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
      dharma <- gratia::dharma_residuals(fit, n = 20, seed = 31)
      expect_identical(is.na(dharma), !keep, info = parameter)
      expect_true(all(dharma[keep] >= 0 & dharma[keep] <= 1), info = parameter)
    }
  }

  invalid_response <- function(y, text) {
    invalid <- observed
    invalid$y <- y
    expect_error(
      mgcv::gam(
        forms,
        data = invalid,
        weights = weight,
        family = case$family(),
        method = "REML"
      ),
      text,
      fixed = TRUE,
      info = parameter
    )
  }
  negative <- observed$y
  negative[1L] <- -1
  invalid_response(negative, "nonnegative numeric response vector")
  only_zeros <- as.numeric(observed$weight == 0)
  invalid_response(only_zeros, "both zeros and positives with positive weight")
}
