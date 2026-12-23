source("helpers.R", local = TRUE)

# Maximize each conditional likelihood directly on the probability scale.
# In particular, the first draw equals its fitted mean, but the likelihood
# is larger at a different mean. Its deviance must survive the tie.
p <- c(0.2, 0.6, 0.3, 0.4, 0.75, 0.15)
phi <- c(3, 8, 0.7, 11, 6, 4)
pars <- cbind(p, phi)
wt <- c(1, 0.5, 2, 1, 0, 1)
m <- c(5, 8, 12, 9, 7, 0)
for (grouped in c(FALSE, TRUE)) {
  if (grouped) {
    family <- beta_binomial()
    observed <- cbind(m, 0)
    draw <- c(1, 0, 12, 7, 1, 0)
    expected <- m * p
    variance <- m * p * (1 - p) * (m + phi) / (1 + phi)
  } else {
    family <- betals()
    observed <- rep(0.45, length(p))
    draw <- c(0.2, 0.8, 0.025, 0.7, 0.55, 0.1)
    expected <- p
    variance <- p * (1 - p) / (1 + phi)
  }
  d <- family$gratia_diagnostics(pars, wt, 1, observed, NULL)
  residual <- d$diagnostic_residuals
  expect_true(is.function(residual), info = family$family)
  if (!is.function(residual)) next
  dev <- vapply(seq_along(draw), function(i) {
    y <- draw[i]
    loglik <- function(prob) {
      a <- prob * phi[i]
      b <- (1 - prob) * phi[i]
      if (!grouped) return(dbeta(y, a, b, log = TRUE))
      lchoose(m[i], y) + lbeta(y + a, m[i] - y + b) - lbeta(a, b)
    }
    sat <- if (grouped && y %in% c(0, m[i])) 0 else
      optimize(loglik, c(0, 1), maximum = TRUE, tol = 1e-10)$objective
    2 * wt[i] * (sat - loglik(p[i]))
  }, numeric(1))
  reference <- ifelse(draw < expected, -1, 1) * sqrt(dev)
  expect_true(reference[1] > 0)
  expect_numeric_equal(residual(draw, "deviance"), reference, 1e-8)
  expect_numeric_equal(residual(draw, "response"), draw - expected, 1e-12)
  pearson <- ifelse(variance > 0, sqrt(wt) * (draw - expected) / sqrt(variance), 0)
  expect_numeric_equal(residual(draw, "pearson"), pearson, 1e-12)
  if (grouped) {
    expect_numeric_equal(residual(cbind(draw, m - draw), "deviance"), reference, 1e-8)
    expect_error(residual(cbind(draw, m - draw + 1), "deviance"), "trial totals")
  } else {
    expect_error(residual(replace(draw, 1, 1), "deviance"), "quantile residuals")
    expect_numeric_equal(residual(replace(draw, 5, 0), "deviance"), reference, 1e-8)
  }
}

# A finite predictor can round to probability one. With one trial the
# fitted mass of a failure is plogis(-eta), independently of precision.
d <- beta_binomial()$gratia_diagnostics(cbind(1, 3), 1, 1, cbind(1, 0),
                                       cbind(40, log(3)))
expect_numeric_equal(d$diagnostic_residuals(0, "deviance"), -sqrt(80), 1e-12)
d <- beta_binomial()$gratia_diagnostics(cbind(c(0, 1), 3), 1, 1,
                                       cbind(c(0, 1), c(1, 0)), NULL)
expect_numeric_equal(d$diagnostic_residuals(c(0, 1), "deviance"), c(0, 0), 1e-12)
