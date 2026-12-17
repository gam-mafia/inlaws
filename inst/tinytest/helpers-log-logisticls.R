# The mean has a log link and the scale has a logit link. Separate offsets
# and smooths allow us to check each inverse link and its derivative.

loglik <- function(y, eta, wt = 1) {
  mu <- exp(eta[, 1])
  s <- plogis(eta[, 2])
  wt * (dlogis(log(y), log(mu * sinpi(s) / (pi * s)), s, log = TRUE) - log(y))
}
set.seed(29)
n <- 240L
dat <- data.frame(
  x = runif(n),
  z = runif(n),
  off1 = runif(n, -0.1, 0.1),
  off2 = runif(n, -0.1, 0.1)
)
pars <- cbind(
  exp(0.4 + sin(6 * dat$x) + dat$off1),
  plogis(-1.6 + 0.8 * dat$z + dat$off2)
)
fam <- log_logisticls()
dat$y <- fam$rd(pars)
forms <- list(y ~ s(x, k = 6) + offset(off1), ~ s(z, k = 5) + offset(off2))
nei <- list(
  a = seq_len(n),
  ma = seq.int(4L, n, 4L),
  d = as.vector(apply(matrix(seq_len(n), 4L), 2L, rev)),
  md = seq.int(4L, n, 4L)
)
check <- function(f, method) {
  expect_identical(f$method, method)
  expect_identical(f$outer.info$conv, "full convergence")
  expect_true(all(is.finite(coef(f))))
  expect_true(all(is.finite(f$gcv.ubre)))
  expect_identical(dim(fitted(f)), c(n, 2L))
  expect_true(all(fitted(f)[, 1] > 0))
  expect_true(all(fitted(f)[, 2] > 0 & fitted(f)[, 2] < 1))
  p <- predict(f, type = "response", se.fit = TRUE)
  l <- predict(f, se.fit = TRUE)
  expect_numeric_equal(p$fit, fitted(f), tolerance = 1e-5)
  expect_numeric_equal(p$fit[, 1], exp(l$fit[, 1]), tolerance = 1e-5)
  expect_numeric_equal(p$fit[, 2], plogis(l$fit[, 2]), tolerance = 1e-5)
  expect_numeric_equal(
    p$se.fit[, 1],
    p$fit[, 1] * l$se.fit[, 1],
    tolerance = 1e-5
  )
  expect_numeric_equal(
    p$se.fit[, 2],
    p$fit[, 2] * (1 - p$fit[, 2]) * l$se.fit[, 2],
    tolerance = 1e-5
  )
  expect_numeric_equal(logLik(f), sum(loglik(dat$y, l$fit)), tolerance = 1e-7)
  expect_true(all(is.finite(residuals(f))))
  expect_true(is.finite(summary(f)$dev.expl))
}
