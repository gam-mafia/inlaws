# A zero weight can crash the native extended-family ML penalty calculation.
# Make sure any regression stops here before calling the native derivatives.
set.seed(22)
d <- data.frame(x = runif(120), w = rep(c(0, 1, 1, 1), 30))
d$y <- rnbinom(nrow(d), mu = 2 * exp(sin(6 * d$x)), size = 3)
form <- y ~ s(x, k = 5)
fam <- gpoisson()
# mgcv uses derivatives for starting values before the ML fitter runs.
# Place a second stop immediately after the family check inside gam.fit4.
fam$initialize <- as.expression(c(
  fam$initialize,
  expression(if (identical(get0("scoreType", inherits = FALSE), "ML"))
    stop("ML guard failed"))
))
G <- gam(form, data = d, weights = w, family = fam, fit = FALSE)
expect_error(gam(G = G, method = "ML"), "zero weights")
expect_error(gam(form, data = d, weights = w, family = fam, method = "ML"),
             "zero weights")
for (method in c("REML", "ML")) {
  dat <- if (method == "ML") subset(d, w > 0) else d
  fit <- gam(form, data = dat, weights = w, family = gpoisson(), method = method)
  expect_identical(fit$method, method)
  expect_true(is.finite(logLik(fit)))
}
