# Derive the endpoint probabilities and overall mean directly from the
# cutpoints so predictions and standard errors have an independent reference.

expect_close <- function(a, b, tol = 1e-7, info = NA_character_) {
  expect_length(a, length(b), info = info)
  expect_true(all(is.finite(a)), info = info)
  expect_true(all(is.finite(b)), info = info)
  expect_true(max(abs(a - b) / (1 + abs(a) + abs(b))) < tol, info = info)
}

# Independent response transformations: do not use the package's component
# or slope functions, so prediction and numerical Jacobian checks cannot share

# the implementation's probability or derivative mistakes.
response_values <- function(eta, par) {
  mu <- plogis(eta)
  p0 <- plogis(par[2] - eta)
  p1 <- plogis(eta - par[3])
  pI <- plogis(eta - par[2]) - plogis(eta - par[3])
  cbind(mu = mu, p0 = p0, pI = pI, p1 = p1, mean = p1 + pI * mu)
}
