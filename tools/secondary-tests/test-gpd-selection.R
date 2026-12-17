source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file("tinytest", "helpers-gpd.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
fam <- gpdlss()

# For negative, zero and positive shapes, fit both parameters as constants.
# Each shape link should recover the independent maximum likelihood
# estimates from a direct Nelder-Mead search.
set.seed(534)
for (shape in c(-0.3, 0, 0.3)) {
  d <- data.frame(y = fam$rd(cbind(rep(2, 600), shape)))
  opt <- optim(
    c(log(2), 0.05),
    function(p) {
      ll <- logdensity(d$y, exp(p[1]), p[2])
      if (any(!is.finite(ll))) {
        return(1e100)
      }
      -sum(ll)
    },
    method = "Nelder-Mead",
    control = list(reltol = 1e-12, maxit = 3000)
  )
  for (link in c("identity", "logshift")) {
    b <- gam(
      list(y ~ 1, ~1),
      data = d,
      family = gpdlss(c("log", link)),
      method = "REML"
    )
    expect_numeric_equal(
      b$fitted.values[1, ],
      c(exp(opt$par[1]), opt$par[2]),
      tolerance = 2e-04,
      info = paste(
        "shape",
        paste(shape, collapse = ","),
        "link",
        paste(link, collapse = ",")
      )
    )
    expect_numeric_equal(
      as.numeric(logLik(b)),
      -opt$value,
      tolerance = 1e-7,
      info = paste(
        "shape",
        paste(shape, collapse = ","),
        "link",
        paste(link, collapse = ",")
      )
    )
    expect_true(
      all(is.finite(residuals(b))),
      info = paste(
        "shape",
        paste(shape, collapse = ","),
        "link",
        paste(link, collapse = ",")
      )
    )
    expect_true(
      is.na(b$null.deviance),
      info = paste(
        "shape",
        paste(shape, collapse = ","),
        "link",
        paste(link, collapse = ",")
      )
    )
  }
}

# Exercise the unconstrained shape link on the same smooths as the
# default log-shift model in the primary suite.
check_gpd_smooth("identity")

# Compare NCV and QNCV smoothing selection for the log scale with
# distinct known offsets on the scale and shape predictors.
set.seed(918)
cvdat <- data.frame(
  x = runif(150),
  o1 = rnorm(150, sd = 0.04),
  o2 = rnorm(150, sd = 0.04)
)
cvdat$y <- fam$rd(cbind(
  exp(0.5 * sin(6 * cvdat$x) + cvdat$o1),
  exp(log(0.7) + cvdat$o2) - 0.5
))
forms <- list(y ~ s(x, k = 6) + offset(o1), ~ 1 + offset(o2))
for (method in c("NCV", "QNCV")) {
  cvfit <- gam(forms, data = cvdat, family = fam, method = method)
  expect_true(cvfit$method == method, info = method)
  expect_true(is.finite(cvfit$gcv.ubre), info = method)
  expect_true(cvfit$sp > 0, info = method)
}
