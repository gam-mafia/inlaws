source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

# REML outer Newton and BFGS agree for a smooth mean predictor.
set.seed(20)
d <- data.frame(x = runif(70))
d$y <- cmpls()$rd(cbind(exp(1 + d$x), exp(0.4 + d$x)))
form <- list(y ~ s(x, k = 4), ~x)
newton <- gam(form, data = d, family = cmpls(), method = "REML")
bfgs <- gam(
  form,
  data = d,
  family = cmpls(),
  method = "REML",
  optimizer = c("outer", "bfgs")
)
expect_reference_equal(coef(newton), coef(bfgs), tolerance = 0.002)

# The nearly linear smooth can have an optimum at infinite smoothing.
# Compare the fitted model and criterion when the penalties diverge.
expect_reference_equal(fitted(newton), fitted(bfgs), tolerance = 0.002)
expect_reference_equal(newton$gcv.ubre, bfgs$gcv.ubre, tolerance = 1e-5)
