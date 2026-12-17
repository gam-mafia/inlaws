source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-pigls-models.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Compare the REML minimum reached by Newton and BFGS on the same data.
newton <- gam(form, data = d, family = pigls(), method = "REML")
check(newton, "REML")
bfgs <- gam(
  form,
  data = d,
  family = pigls(),
  method = "REML",
  optimizer = c("outer", "bfgs")
)
check(bfgs, "REML")
expect_scaled_equal(newton$gcv.ubre, bfgs$gcv.ubre, tolerance = 1e-5)
expect_scaled_equal(log(fitted(newton)), log(fitted(bfgs)), tolerance = 0.002)

# Fully parametric likelihood weighting and joint likelihood optimization.
d$w <- rep(0:3, length.out = n)
pform <- list(y ~ x + offset(a), ~ z + offset(b))
weighted <- gam(pform, data = d, weights = w, family = pigls(), method = "REML")
replicated <- gam(
  pform,
  data = d[rep(seq_len(n), d$w), ],
  family = pigls(),
  method = "REML"
)
positive_weights <- gam(
  pform,
  data = d[d$w > 0, ],
  weights = w,
  family = pigls(),
  method = "REML"
)
expect_scaled_equal(coef(weighted), coef(replicated), tolerance = 1e-5)
expect_scaled_equal(coef(weighted), coef(positive_weights), tolerance = 1e-5)
expect_scaled_equal(
  as.numeric(logLik(weighted)),
  as.numeric(logLik(replicated)),
  tolerance = 1e-5
)
objective <- function(z) {
  -sum(d$w * pmf(d$y, exp(z[1] + z[2] * d$x + d$a), z[3] + z[4] * d$z + d$b))
}
mle <- optim(
  coef(weighted) + 0.01,
  objective,
  method = "BFGS",
  control = list(reltol = 1e-12)
)
expect_scaled_equal(coef(weighted), mle$par, tolerance = 2e-4)
expect_scaled_equal(as.numeric(logLik(weighted)), -mle$value, tolerance = 1e-5)

# A missing covariate must be dropped before QNCV builds neighbourhoods.
d$x[1] <- NA
qcv <- gam(form, data = d, family = pigls(), method = "QNCV")
expect_true(qcv$method == "QNCV")
expect_true(is.finite(qcv$gcv.ubre))
