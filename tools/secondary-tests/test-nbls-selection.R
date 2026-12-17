source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-nbls.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Compare three optimisers on the same pair of smooths. They should
# agree on both the REML criterion and the fitted response parameters.
optimisers <- list(
  Newton = c("outer", "newton"),
  BFGS = c("outer", "bfgs"),
  EFS = "efs"
)
fits <- lapply(optimisers, function(opt) {
  gam(
    form,
    data = d,
    family = nbls(),
    method = "REML",
    optimizer = opt,
    control = control
  )
})
newton <- fits$Newton
for (name in names(fits)) {
  candidate <- fits[[name]]
  check_nbls_fit(candidate)
  expect_max_error(
    candidate$gcv.ubre,
    newton$gcv.ubre,
    tolerance = 1e-5,
    info = name
  )
  expect_max_error(
    log(candidate$fitted.values),
    log(newton$fitted.values),
    tolerance = 0.01,
    info = name
  )
}

# Restart the identity and square-root link models with the fitted
# coefficients and fixed penalties to check the response transformation.
for (link in c("identity", "sqrt")) {
  alternative <- gam(
    form,
    data = d,
    family = nbls(list(link, "log")),
    method = "REML"
  )
  expect_max_error(
    predict(alternative, type = "response"),
    alternative$fitted.values,
    tolerance = 1e-6,
    info = paste("link", link)
  )
  expect_max_error(
    alternative$l,
    sum(dnbinom(
      d$y,
      mu = alternative$fitted.values[, 1],
      size = alternative$fitted.values[, 2],
      log = TRUE
    )),
    tolerance = 1e-6,
    info = paste("link", link)
  )
  restarted <- gam(
    form,
    data = d,
    family = nbls(list(link, "log")),
    method = "REML",
    start = coef(alternative),
    sp = alternative$sp
  )
  expect_max_error(
    coef(restarted),
    coef(alternative),
    tolerance = 1e-4,
    info = paste("link", link)
  )
}

# Duplicating the mean covariate makes the design rank deficient.
# The fitted mean and size should still agree with the full-rank model.
d$xcopy <- d$x
rankdef <- gam(
  list(y ~ x + xcopy, ~z),
  data = d,
  family = nbls(),
  method = "REML"
)
fullrank <- gam(list(y ~ x, ~z), data = d, family = nbls(), method = "REML")
expect_max_error(
  rankdef$fitted.values,
  fullrank$fitted.values,
  tolerance = 1e-5
)

# A single smooth contributes to both predictors. Check its fourth-order
# derivatives via agreement of Newton and BFGS smoothing selection.
sharedform <- list(y ~ 1 + offset(a), ~ 1 + offset(b), 1 + 2 ~ s(x, k = 5) - 1)
shared <- gam(sharedform, data = d, family = nbls(), method = "REML")
shared_bfgs <- gam(
  sharedform,
  data = d,
  family = nbls(),
  method = "REML",
  optimizer = c("outer", "bfgs")
)
expect_max_error(shared$gcv.ubre, shared_bfgs$gcv.ubre, tolerance = 1e-5)
expect_max_error(
  predict(shared, type = "response"),
  shared$fitted.values,
  tolerance = 1e-6
)
nd <- d[1:11, ]
expect_length(shared$family$rd(predict(shared, nd, type = "response")), 11L)
