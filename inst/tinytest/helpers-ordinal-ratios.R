# brms parameterization, using plain probabilities on moderate inputs.
ordinal_prob <- function(eta, link, ratio, discrimination = FALSE) {
  F <- switch(
    link,
    logit = plogis,
    probit = pnorm,
    cloglog = function(z) 1 - exp(-exp(z)),
    loglog = function(z) exp(-exp(-z)),
    cauchit = pcauchy
  )
  if (discrimination) {
    disc <- exp(eta[, ncol(eta)])
    eta <- eta[, -ncol(eta), drop = FALSE]
  } else {
    disc <- 1
  }
  tau <- cbind(-1, eta[, -1L, drop = FALSE])
  z <- disc * (eta[, 1L] - tau)
  advance <- if (ratio == "continuation") F(z) else 1 - F(-z)
  survival <- cbind(
    1,
    t(matrix(apply(advance, 1L, cumprod), ncol(advance), nrow(eta)))
  )
  survival * cbind(1 - advance, 1)
}
make_y <- function(prob) {
  u <- runif(nrow(prob))
  1L + rowSums(t(apply(prob, 1L, cumsum))[, -ncol(prob), drop = FALSE] < u)
}

# Compare stopping at each stage using a smooth location and a linear
# discrimination effect. Both predictors have offsets. Drop two rows
# with missing values and retain one row with a zero weight.
n <- 450L
set.seed(4795)
stopping_data <- data.frame(
  x = runif(n),
  z = runif(n, -1, 1),
  a = runif(n, -0.15, 0.15),
  b = runif(n, -0.05, 0.05),
  w = runif(n, 0.8, 1.2)
)
stopping_data$w[8] <- 0
stopping_data$y <- make_y(ordinal_prob(
  cbind(
    -0.6 + 0.85 * sin(2 * pi * stopping_data$x) + stopping_data$a,
    -0.3,
    0.35,
    0.3 * stopping_data$z + stopping_data$b
  ),
  "cloglog",
  "stopping",
  TRUE
))
stopping_data$x[2] <- NA_real_
stopping_data$b[13] <- NA_real_
forms <- list(y ~ s(x, k = 6) + offset(a), ~1, ~1, ~ 0 + z + offset(b))
used <- complete.cases(stopping_data)

fit_stopping <- function(method) {
  fit <- gam(
    forms,
    family = stopping_ratio(4, "cloglog", discrimination = TRUE),
    data = stopping_data,
    weights = w,
    method = method,
    na.action = na.exclude
  )
  expect_identical(fit$method, method)
  expect_length(fit$sp, 1L)
  expect_true(fit$sp > 0)
  expect_true(is.finite(fit$sp))
  expect_true(is.finite(fit$gcv.ubre))
  expect_true(all(is.finite(coef(fit))))
  expect_true(all(is.finite(vcov(fit))))
  expect_identical(fit$outer.info$conv, "full convergence")
  eta_fit <- fit$linear.predictors
  p <- ordinal_prob(eta_fit, "cloglog", "stopping", TRUE)
  rows <- cbind(seq_len(nrow(p)), stopping_data$y[used])
  expect_numeric_equal(
    logLik(fit),
    sum(stopping_data$w[used] * log(p[rows])),
    tolerance = 1e-6
  )
  expect_numeric_equal(
    predict(fit, stopping_data[used, ], type = "response"),
    p,
    tolerance = 1e-6
  )
  expect_numeric_equal(
    predict(fit, stopping_data[used, ], type = "link"),
    eta_fit,
    tolerance = 1e-6
  )
  fit
}

# The three-category continuation model has independent smooth effects
# on location and discrimination. Use the same data to test invalid formulas.
continuation_data <- function() {
  set.seed(8131)
  ds <- data.frame(
    x = runif(700L),
    z = runif(700L),
    a = runif(700L, -0.05, 0.05)
  )
  ds$y <- make_y(ordinal_prob(
    cbind(
      -0.75 + 0.6 * sin(2 * pi * ds$x) + ds$a,
      -0.3,
      0.5 * sin(2 * pi * ds$z)
    ),
    "probit",
    "continuation",
    TRUE
  ))
  ds
}
