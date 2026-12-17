# Independent brms likelihood at unit discrimination, with one free
# intercept for each log gap after the anchored first conditional threshold.
inverse <- list(
  logit = plogis,
  probit = pnorm,
  cloglog = function(x) -expm1(-exp(x)),
  loglog = function(x) exp(-exp(-x)),
  cauchit = pcauchy
)
category_probabilities <- function(eta, link = "logit", gaps = NULL) {
  if (is.null(gaps)) {
    gaps <- exp(eta[, -(1:2), drop = FALSE])
  }
  cdf <- matrix(1, nrow(eta), ncol(gaps) + 3L)
  cdf[, 1L] <- 0
  threshold <- rep(-1, nrow(eta))
  for (j in seq_len(ncol(gaps) + 1L)) {
    cdf[, j + 1L] <- inverse[[link]](threshold - eta[, 1L])
    if (j <= ncol(gaps)) threshold <- threshold + gaps[, j]
  }
  conditional <- cdf[, -1L, drop = FALSE] - cdf[, -ncol(cdf), drop = FALSE]
  cbind(plogis(eta[, 2L]), plogis(-eta[, 2L]) * conditional)
}
case_loglik <- function(y, eta, w, link = "logit") {
  w * log(category_probabilities(eta, link)[cbind(seq_along(y), y + 1L)])
}

# Generate positive grades from a latent logistic response, then use
# a separate smooth to decide which rows take the hurdle value zero.
set.seed(1897)
n <- 360L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  os = runif(n, -0.3, 0.3),
  oh = runif(n, -0.25, 0.25),
  w = sample(0:3, n, TRUE, c(0.02, 0.64, 0.26, 0.08))
)
severity <- with(d, -0.15 + 1.35 * sin(2 * pi * x) + os)
hurdle <- with(d, -0.4 + 1.45 * cos(2 * pi * z) + oh)
d$y <- as.integer(cut(severity + rlogis(n), c(-Inf, -1, -0.1, 1, Inf)))
d$y[runif(n) < plogis(hurdle)] <- 0L
forms <- list(y ~ s(x, k = 6) + offset(os), ~ s(z, k = 6) + offset(oh))

# Reverse each deleted pair when scoring the neighbourhood.
rows <- seq_len(n)
ends <- seq(2L, n, by = 2L)
held_rows <- as.vector(matrix(rows, 2L)[2:1, ])
nei <- list(a = rows, ma = ends, d = held_rows, md = ends, jackknife = FALSE)
gamma <- 1.1
fit_model <- function(method, sp = NULL) {
  gam(
    forms,
    data = d,
    weights = w,
    family = hurdle_cumulative(R = 5L),
    method = method,
    sp = sp,
    gamma = gamma,
    nei = if (method == "REML") NULL else nei
  )
}

# A flexible fit should beat a model with heavy penalties on both smooths.
# Recover the probabilities from the fitted severity and hurdle predictors
# and the two free log gaps between thresholds.
check_fit <- function(method) {
  fit <- fit_model(method)
  expect_identical(fit$method, method)
  expect_length(fit$sp, 2L)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0))
  expect_true(all(is.finite(fit$Vp)))
  expect_true(is.finite(fit$gcv.ubre))
  expect_identical(fit$outer.info$conv, "full convergence")
  fixed <- fit_model(method, sp = rep(1e4, 2L))
  expect_true(as.numeric(fit$gcv.ubre) < as.numeric(fixed$gcv.ubre) - 0.01)
  eta_fit <- predict(fit, type = "link")
  expect_identical(dim(eta_fit), c(n, 4L))
  expect_numeric_equal(
    fitted(fit),
    category_probabilities(eta_fit),
    tolerance = 1e-7
  )
  expect_numeric_equal(
    predict(fit, type = "response"),
    fitted(fit),
    tolerance = 1e-7
  )
  expect_numeric_equal(
    predict(fit, newdata = d, type = "response"),
    fitted(fit),
    tolerance = 1e-7
  )
  expect_numeric_equal(rowSums(fitted(fit)), rep(1, n), tolerance = 1e-12)
  expect_numeric_equal(
    logLik(fit),
    sum(case_loglik(d$y, eta_fit, d$w)),
    tolerance = 1e-7
  )
  fit
}

# Exercise plot construction and rendering, closing the device on errors.
check_plot <- function(plot) {
  path <- tempfile(fileext = ".pdf")
  grDevices::pdf(path)
  tryCatch(
    {
      expect_inherits(plot, "patchwork")
      print(plot)
    },
    finally = invisible(grDevices::dev.off())
  )
  expect_true(file.size(path) > 1000)
  unlink(path)
}
