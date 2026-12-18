source("helpers.R", local = TRUE)

# During the NCV jackknife gam.outer replaces only the inverse-linked
# parameters. The fitted object has not yet been through family$postproc.
held <- function(family, y, mu, eta) {
  family$residuals(list(
    family = family, y = y, prior.weights = wt, fitted.values = mu,
    linear.predictors = matrix(0, nrow(mu), ncol(mu)),
    gcv.ubre = structure(0, eta.cv = eta)
  ), type = "deviance")
}
wt <- c(1, 0.5, 2, 0)
y <- c(0, 0.4, 3, 1)
mu <- c(1, 2, 1.5, 3)
disp <- c(0.7, 0.8, 1, 0.9)
gate <- c(-800, -1, 0.2, -2)
p <- plogis(gate)
eta <- cbind(log(mu), log(disp), gate)
pars <- cbind(exp(eta[, 1:2]), p)
# Preserve the finite predictor for a probability that rounds to zero.
gate_dev <- -2 * plogis(ifelse(y == 0, gate, -gate), log.p = TRUE)
ratio <- ifelse(y > 0, y / mu, 1)
for (family in list(hurdle_gamma(), hurdle_lognormal())) {
  pos_dev <- if (family$distribution == "gamma") {
    2 * (ratio - 1 - log(ratio)) / disp
  } else {
    (log(ratio) / disp + disp / 2)^2
  }
  dev <- wt * (gate_dev + ifelse(y > 0, pos_dev, 0))
  expected <- sign(y - mu * (1 - p)) * sqrt(dev)
  expect_numeric_equal(held(family, y, pars, eta), expected, 1e-12,
                       info = family$family)
}

# For ordinal grades the sign depends on the mean of the full probability
# distribution, both for the original fit and for the held-out prediction.
family <- hurdle_cumulative(4)
y <- 0:3
for (eta in list(matrix(0, 4, 3), cbind(c(-1, 2, -2, 1), -0.5, log(1.5)))) {
  p <- plogis(eta[, 2])
  gap <- exp(eta[, 3])
  below <- plogis(-1 - eta[, 1])
  through <- plogis(-1 + gap - eta[, 1])
  prob <- cbind(p, (1 - p) * cbind(below, through - below, 1 - through))
  direction <- ifelse(y < drop(prob %*% (0:3)), -1, 1)
  expected <- direction * sqrt(-2 * wt * log(prob[cbind(1:4, y + 1L)]))
  expect_numeric_equal(held(family, y, cbind(eta[, 1], p, gap), eta),
                       expected, 1e-12)
}
