directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-zinb.R"), local = TRUE)

# Delete each observation and its neighbour, predicting the first. This
# makes mgcv scale jackknife updates by the held-out/full residual ratio.
set.seed(689)
n <- 200L
d <- data.frame(x = runif(n), z = runif(n))
d$y <- rbinom(n, 1, 0.6) * rnbinom(n, mu = exp(1 + sin(2 * pi * d$x)), size = 2)
i <- seq_len(n)
nei <- list(a = as.vector(rbind(i, c(i[-1], 1L))), ma = 2L * i, d = i, md = i)
fit <- function(family) {
  gam(list(y ~ s(x, k = 5), ~ z, ~ 1), family = family, data = d,
      method = "NCV", nei = nei)
}

# Build deviance residuals from the current fitted values alone. For the
# hurdle model the saturated mass is one for zero and one, and can be
# maximised directly over the NB mean for larger counts at fixed size.
reference <- function(object, type = "deviance", ...) {
  y <- object$y
  mu <- object$fitted.values[, 1]
  p <- object$fitted.values[, 2]
  theta <- object$fitted.values[, 3]
  hurdle <- object$family$hurdle
  mass <- zinb_mass(y, mu, p, theta, hurdle)
  expected <- p * mu
  if (hurdle) {
    expected <- expected / (1 - dnbinom(0, mu = mu, size = theta))
    saturated <- rep(1, length(y))
    for (j in which(y > 1)) {
      saturated[j] <- optimize(
        function(m) zinb_mass(y[j], m, 1, theta[j], TRUE),
        c(0, y[j]), maximum = TRUE, tol = 1e-8
      )$objective
    }
  } else {
    saturated <- dnbinom(y, mu = y, size = theta)
  }
  sign(y - expected) * sqrt(2 * object$prior.weights * pmax(0, log(saturated / mass)))
}

for (name in names(zinb_families)) {
  family <- zinb_families[[name]]()
  model <- fit(family)
  expect_identical(model$outer.info$conv, "full convergence", info = name)
  # mgcv saves the original covariance only when applying the correction.
  expect_true(is.matrix(attr(model$Ve, "Vp")), info = name)
  family$residuals <- reference
  ref <- fit(family)
  expect_scaled_equal(vcov(model), vcov(ref), 1e-7, info = name)
}
