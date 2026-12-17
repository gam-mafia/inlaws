# Exact observations have equal endpoints. Censor selected rows on the
# left or right and report only a finite interval for one row in four.
censor_gamma <- function(y) {
  group <- seq_along(y) %% 4L
  left <- group == 0L & y < 1
  right <- group == 1L & y > 2
  interval <- group == 2L

  bounds <- cbind(y, y)
  bounds[left, ] <- cbind(rep(1, sum(left)), rep(-Inf, sum(left)))
  bounds[right, ] <- cbind(rep(2, sum(right)), rep(Inf, sum(right)))
  bounds[interval, ] <- cbind(0.9 * y[interval], 1.1 * y[interval])
  bounds
}

# The mean depends on x, the scale depends on z, and the transformed shape
# r = 1 + sigma * Q depends on x. Separate offsets exercise all three links.
gen_gamma_data <- function(n = 450L) {
  set.seed(23)
  dat <- data.frame(
    x = runif(n),
    z = runif(n),
    mean_offset = runif(n, -0.1, 0.1),
    scale_offset = runif(n, -0.1, 0.1),
    shape_offset = runif(n, -0.05, 0.05)
  )
  mu <- exp(0.5 + 0.5 * sin(6 * dat$x) + dat$mean_offset)
  sigma <- exp(-0.7 + 0.3 * dat$z + dat$scale_offset)
  r <- exp(0.2 + 0.1 * dat$x + dat$shape_offset)
  dat$y <- gen_gammalss()$rd(cbind(mu, sigma, r))
  dat
}

gen_gamma_formula <- list(
  y ~ s(x, k = 5) + offset(mean_offset),
  ~ s(z, k = 4) + offset(scale_offset),
  ~ x + offset(shape_offset)
)

# Censoring reduces the information about scale and shape. For the main
# censored fits estimate an intercept for each and supply the offsets.
cgen_gamma_data <- function(n = 200L) {
  set.seed(31)
  dat <- data.frame(
    x = runif(n),
    mean_offset = runif(n, -0.05, 0.05),
    scale_offset = runif(n, -0.05, 0.05),
    shape_offset = runif(n, -0.02, 0.02)
  )
  mu <- exp(0.5 + 0.5 * sin(6 * dat$x) + dat$mean_offset)
  sigma <- exp(-0.7 + dat$scale_offset)
  r <- exp(0.15 + dat$shape_offset)
  dat$underlying <- gen_gammalss()$rd(cbind(mu, sigma, r))
  dat$y <- censor_gamma(dat$underlying)
  dat
}

cgen_gamma_formula <- list(
  y ~ s(x, k = 5) + offset(mean_offset),
  ~ 1 + offset(scale_offset),
  ~ 1 + offset(shape_offset)
)

check_gamma_fit <- function(fit, dat, method, label) {
  expect_identical(fit$method, method, info = label)
  expect_identical(fit$outer.info$conv, "full convergence", info = label)
  expect_true(all(is.finite(coef(fit))), info = label)
  expect_true(is.finite(fit$gcv.ubre), info = label)
  expect_identical(dim(fitted(fit)), c(nrow(dat), 3L), info = label)
  expect_identical(colnames(fitted(fit)), c("mu", "sigma", "r"), info = label)
  expect_true(all(fitted(fit) > 0), info = label)

  # All three links are logarithmic. The delta method scales the standard
  # error of each linear predictor by its exponentiated value.
  response <- predict(fit, type = "response", se.fit = TRUE)
  link <- predict(fit, type = "link", se.fit = TRUE)
  expect_numeric_equal(response$fit, fitted(fit), 1e-5, info = label)
  expect_numeric_equal(response$fit, exp(link$fit), 1e-5, info = label)
  expect_numeric_equal(
    response$se.fit, response$fit * link$se.fit, 1e-5, info = label
  )

  # Recompute the likelihood directly from the original observations.
  # Censored rows contribute a log probability, exact rows a log density.
  evaluation <- fit$family$evaluate(dat$y, link$fit)
  reported <- logLik(fit)
  expect_numeric_equal(reported, sum(evaluation$ell[, 1]), 1e-8, info = label)
  expect_numeric_equal(
    AIC(fit), -2 * as.numeric(reported) + 2 * attr(reported, "df"),
    1e-5, info = label
  )
  expect_true(all(is.finite(residuals(fit))), info = label)

  if (is.matrix(dat$y)) {
    # Only an exact observation has a known response error.
    expect_true(fit$null.deviance > fit$deviance, info = label)
    exact <- dat$y[, 1] == dat$y[, 2]
    for (type in c("response", "pearson")) {
      errors <- residuals(fit, type = type)
      expect_true(all(is.na(errors[!exact])), info = paste(label, type))
      expect_true(all(is.finite(errors[exact])), info = paste(label, type))
    }
  } else {
    # The first parameter is the arithmetic mean. Standardising response
    # errors by the model's standard deviation gives Pearson residuals.
    expect_true(is.finite(summary(fit)$dev.expl), info = label)
    diagnostics <- fit$family$gratia_diagnostics(
      response$fit, fit$prior.weights, 1, fit$y, link$fit
    )
    expect_numeric_equal(
      diagnostics$mean, response$fit[, 1], 1e-5, info = label
    )
    errors <- dat$y - diagnostics$mean
    expect_numeric_equal(residuals(fit, "response"), errors, 1e-5, info = label)
    expect_numeric_equal(
      residuals(fit, "pearson"), errors / sqrt(diagnostics$variance),
      1e-5, info = label
    )
  }
}

# Check case weights without smooths. Integer weights should be equivalent
# to dropping zero-weight rows and physically repeating the others.
check_gamma_weights <- function(model, dat, family, predictors) {
  weighted <- gam(
    model, data = dat, weights = count, family = family, method = "REML"
  )
  rows <- rep(seq_len(nrow(dat)), dat$count)
  replicated <- gam(
    model, data = dat[rows, ], family = family, method = "REML"
  )
  expect_numeric_equal(coef(weighted), coef(replicated), 1e-5)
  expect_numeric_equal(logLik(weighted), logLik(replicated), 1e-5)

  # Without a penalty we can maximise the same weighted log likelihood
  # directly from the linear predictors, independently of gam().
  objective <- function(beta) {
    log_density <- family$evaluate(dat$y, predictors(beta))$ell[, 1]
    -sum(dat$count * log_density)
  }
  reference <- optim(
    coef(weighted) + 0.01,
    objective,
    method = "BFGS",
    control = list(reltol = 1e-12)
  )
  expect_numeric_equal(coef(weighted), reference$par, 2e-4)
  expect_numeric_equal(logLik(weighted), -reference$value, 1e-7)
}

# Both families require a positive total case weight and a GAM fit.
check_gamma_errors <- function(model, linear, dat, family) {
  for (weight in c(-1, 0)) {
    dat$bad_weight <- weight
    expect_error(
      gam(linear, data = dat, weights = bad_weight, family = family),
      "nonnegative weights|positive total",
      info = paste("All weights equal", weight)
    )
  }
  for (discrete in c(FALSE, TRUE)) {
    for (method in c("fREML", "NCV")) {
      expect_error(
        suppressWarnings(
          bam(
            model, data = dat, family = family, method = method,
            discrete = discrete
          )
        ),
        "general families|gam\\(\\)",
        info = paste(method, "discrete", discrete)
      )
    }
  }
}

# Keep the REML smoothing parameters fixed. Delete rows 4:6 twice, predict
# row 5 both times, and predict rows 12 and 10 in reverse order after the
# second deletion. The censored sample includes all four observation types
# among the scored rows.
check_gamma_scores <- function(model, dat, family, sp) {
  neighbours <- list(
    a = c(4, 5, 6, 10, 11, 12, 4, 5, 6, 19, 20, 21),
    ma = c(3, 6, 9, 12),
    d = c(5, 12, 10, 5, 20),
    md = c(1, 3, 4, 5),
    jackknife = FALSE
  )
  setup <- gam(model, data = dat, family = family, method = "REML", fit = FALSE)
  index <- neighbours$d
  y <- if (is.matrix(dat$y)) dat$y[index, ] else dat$y[index]
  for (method in c("NCV", "QNCV")) {
    fit <- gam(
      G = setup, sp = sp, method = method, nei = neighbours, gamma = 1.2
    )
    expect_identical(fit$method, method, info = method)
    training <- fit$linear.predictors[index, , drop = FALSE]
    held_out <- attr(fit$gcv.ubre, "eta.cv")
    expect_identical(dim(held_out), dim(training), info = method)

    # Move along all three predictors together to include the mixed partials.
    # NCV uses the log likelihood at the held-out predictors. QNCV uses its
    # quadratic expansion at the training predictors, estimated numerically
    # here without the family's analytic derivatives.
    log_likelihood <- function(t) {
      eta <- training + t * (held_out - training)
      sum(family$evaluate(y, eta)$ell[, 1])
    }
    baseline <- log_likelihood(0)
    if (method == "NCV") {
      change <- log_likelihood(1) - baseline
    } else {
      h <- 0.01
      minus <- log_likelihood(-h)
      plus <- log_likelihood(h)
      minus_two <- log_likelihood(-2 * h)
      plus_two <- log_likelihood(2 * h)
      slope <- (minus_two - 8 * minus + 8 * plus - plus_two) / (12 * h)
      curvature <- (
        -minus_two + 16 * minus - 30 * baseline + 16 * plus - plus_two
      ) / (12 * h^2)
      change <- slope + curvature / 2
    }
    expect_numeric_equal(
      fit$gcv.ubre, -baseline - 1.2 * change, 1e-8, info = method
    )
  }
}
