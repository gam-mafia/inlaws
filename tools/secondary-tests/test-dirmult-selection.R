source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-dirmult-smoothing.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Record which optimiser mgcv calls for each criterion. Each tracer
# captures the local recorder, so serial and parallel runs keep their
# state private. Remove every installed trace even if a fit fails.
check_optimisers <- function() {
  ns <- asNamespace("mgcv")
  routes <- character()
  allocations <- 0L
  record <- function(route) routes <<- c(routes, route)
  count_allocation <- function() allocations <<- allocations + 1L
  trace(
    "trind.generator",
    tracer = bquote(.(count_allocation)()),
    where = ns,
    print = FALSE
  )
  on.exit(untrace("trind.generator", where = ns), add = TRUE)

  # Constructing the family should avoid building the full fourth-order
  # index array until the Newton fit needs it.
  fam <- dirmult(2)
  expect_true(allocations == 0L)
  trace(
    "newton",
    tracer = bquote(.(record)(paste("newton", scoreType))),
    where = ns,
    print = FALSE
  )
  on.exit(untrace("newton", where = ns), add = TRUE)
  trace(
    "bfgs",
    tracer = bquote(.(record)(paste(
      "bfgs",
      scoreType,
      isTRUE(family$qapprox)
    ))),
    where = ns,
    print = FALSE
  )
  on.exit(untrace("bfgs", where = ns), add = TRUE)
  trace("efsud", tracer = bquote(.(record)("efs")), where = ns, print = FALSE)
  on.exit(untrace("efsud", where = ns), add = TRUE)

  # Estimate all three penalties by REML and compare the objective at
  # each optimum with Newton's value.
  newton <- gam(form, family = fam, data = d, weights = w, method = "REML")
  bfgs <- gam(
    form,
    family = dirmult(2),
    data = d,
    weights = w,
    method = "REML",
    optimizer = c("outer", "bfgs")
  )
  efs <- gam(
    form,
    family = dirmult(2),
    data = d,
    weights = w,
    method = "REML",
    optimizer = "efs"
  )
  expect_identical(routes, c("newton REML", "bfgs REML FALSE", "efs"))
  fits <- list(Newton = newton, BFGS = bfgs, EFS = efs)
  for (optimiser in names(fits)) {
    fit <- fits[[optimiser]]
    expect_true(fit$method == "REML", info = optimiser)
    expect_length(fit$sp, 3L, info = optimiser)
    expect_true(fit$outer.info$conv == "full convergence", info = optimiser)
    expect_true(all(is.finite(fit$sp)), info = optimiser)
    expect_true(all(is.finite(vcov(fit))), info = optimiser)
  }
  expect_scaled_equal(newton$gcv.ubre, bfgs$gcv.ubre, tolerance = 1e-7)
  expect_scaled_equal(coef(newton), coef(bfgs), tolerance = 5e-4)
  expect_scaled_equal(newton$gcv.ubre, efs$gcv.ubre, tolerance = 1e-5)

  # Both cross-validation criteria should use BFGS. Only QNCV sets
  # the quadratic approximation flag.
  routes <- character()
  for (method in c("NCV", "QNCV")) {
    fit <- gam(
      form,
      family = dirmult(2),
      data = d,
      weights = w,
      method = method
    )
    expect_true(fit$method == method, info = method)
    expect_length(fit$sp, 3L, info = method)
    expect_identical(fit$family$qapprox, method == "QNCV", info = method)
    expect_true(fit$outer.info$conv == "full convergence", info = method)
    expect_true(is.finite(fit$gcv.ubre), info = method)
    expect_true(is.finite(fit$NCV), info = method)
    expect_true(all(is.finite(vcov(fit))), info = method)
  }
  expect_identical(routes, c("bfgs NCV FALSE", "bfgs NCV TRUE"))
  expect_true(allocations == 1L)
}

check_optimisers()

fam <- dirmult(2)
# Score unpenalised models with and without jackknife covariance.
unpenalized <- list(y ~ 1 + offset(o), ~1, ~1)
for (method in c("NCV", "QNCV")) {
  fit <- gam(
    unpenalized,
    family = fam,
    data = d,
    weights = w,
    method = method,
    nei = list(jackknife = FALSE)
  )
  expect_true(fit$method == method, info = method)
  expect_length(fit$sp, 0L, info = method)
  expect_true(is.finite(fit$gcv.ubre), info = method)
  default <- gam(
    unpenalized,
    family = fam,
    data = d,
    weights = w,
    method = method
  )
  expect_true(default$method == method, info = method)
  expect_true(is.finite(default$gcv.ubre), info = method)
  expect_true(is.finite(default$NCV), info = method)
  expect_true(all(is.finite(vcov(default))), info = method)
}
