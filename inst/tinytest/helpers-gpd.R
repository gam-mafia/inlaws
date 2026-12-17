# An independent density for likelihood checks and numerical MLEs.
logdensity <- function(y, sigma, xi) {
  if (any(sigma <= 0 | 1 + xi * y / sigma <= 0)) {
    return(rep(-Inf, length(y)))
  }
  if (length(xi) == 1 && xi == 0) {
    return(-log(sigma) - y / sigma)
  }
  -log(sigma) - (1 + 1 / xi) * log1p(xi * y / sigma)
}

# Allow both parameters to vary smoothly as shape crosses zero. Check
# support, predictions, standard errors and the distribution of the PIT.
check_gpd_smooth <- function(link) {
  fam <- gpdlss(c("log", link))
  set.seed(142)
  d <- data.frame(x = runif(700))
  truth <- cbind(exp(0.3 + 0.5 * sin(6 * d$x)), -0.2 + 0.4 * d$x)
  d$y <- fam$rd(truth)
  b <- gam(
    list(y ~ s(x, k = 5), ~ s(x, k = 4)),
    data = d,
    family = gpdlss(c("log", link)),
    method = "REML"
  )
  expect_true(all(is.finite(coef(b))))
  expect_true(all(1 + b$fitted.values[, 2] * d$y / b$fitted.values[, 1] > 0))
  expect_true(mean(abs(log(b$fitted.values[, 1] / truth[, 1]))) < 0.3)
  pr <- predict(b, type = "response", se.fit = TRUE)
  lp <- predict(b, type = "link", se.fit = TRUE)
  expect_numeric_equal(pr$fit, b$fitted.values, tolerance = 1e-7)
  expect_numeric_equal(pr$fit[, 1], exp(lp$fit[, 1]), tolerance = 1e-7)
  expect_numeric_equal(
    pr$fit[, 2],
    b$family$linfo[[2]]$linkinv(lp$fit[, 2]),
    tolerance = 1e-7
  )
  expect_numeric_equal(
    pr$se.fit[, 1],
    exp(lp$fit[, 1]) * lp$se.fit[, 1],
    tolerance = 1e-7
  )
  expect_numeric_equal(
    pr$se.fit[, 2],
    b$family$linfo[[2]]$mu.eta(lp$fit[, 2]) * lp$se.fit[, 2],
    tolerance = 1e-7
  )
  nd <- data.frame(x = c(0.1, 0.4, 0.8))
  pm <- predict(b, nd, type = "response")
  for (p in c(0.1, 0.9)) {
    expect_numeric_equal(
      fam$cdf(fam$qf(p, pm), pm),
      rep(p, nrow(pm)),
      tolerance = 1e-7,
      info = paste("probability", p)
    )
  }
  set.seed(4)
  sim <- fam$rd(pm)
  set.seed(4)
  expect_numeric_equal(sim, fam$qf(runif(nrow(pm)), pm), tolerance = 1e-7)
  expect_length(sim, 3L)
  expect_true(all(sim >= 0))
  pit <- fam$cdf(d$y, b$fitted.values)
  expect_true(all(is.finite(qnorm(pit))))
  expect_true(abs(mean(pit) - 0.5) < 0.05)
}
