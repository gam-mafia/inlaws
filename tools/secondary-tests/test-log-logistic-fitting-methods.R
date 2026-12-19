source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-log-logistic-models.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Compare the default BAM fit with the explicit scale = 1 fit used
# for the absolute log-likelihood checks.
check_default <- function(default, explicit) {
  expect_true(isTRUE(default$converged))
  expect_identical(default$method, explicit$method)
  expect_numeric_equal(coef(default), coef(explicit), tolerance = 1e-8)
  expect_numeric_equal(default$sp, explicit$sp, tolerance = 1e-8)
  expect_numeric_equal(
    default$family$getTheta(),
    explicit$family$getTheta(),
    tolerance = 1e-8
  )
  expect_numeric_equal(default$Vp, explicit$Vp, tolerance = 1e-8)
  expect_numeric_equal(default$gcv.ubre, explicit$gcv.ubre, tolerance = 1e-8)
  expect_numeric_equal(default$deviance, explicit$deviance, tolerance = 1e-8)
  expect_numeric_equal(AIC(default), AIC(explicit), tolerance = 1e-8)
  expect_numeric_equal(
    predict(default, type = "response"),
    fitted(explicit),
    tolerance = 1e-8
  )
  expect_numeric_equal(default$sig2, 1, tolerance = 1e-5)
}

# Each fitting method must support fixed and estimated scale. For BAM
# verify the default scale and the effect of discretizing the smooth.
for (fixed in c(FALSE, TRUE)) {
  theta <- if (fixed) 0.25 else NULL
  for (method in c("REML", "ML", "NCV", "QNCV")) {
    f <- gam(form, data = d, family = log_logistic(theta), method = method)
    check(f, method, fixed)
    if (method %in% c("NCV", "QNCV")) {
      expect_identical(f$family$qapprox, method == "QNCV", info = method)
      expect_true(is.finite(f$gcv.ubre), info = method)
    }
    if (method == "NCV" && !fixed) loo <- f
  }
  for (method in c("REML", "ML", "fREML")) {
    f <- bam(
      form,
      data = d,
      family = log_logistic(theta),
      method = method,
      scale = 1,
      nthreads = 1
    )
    check(f, method, fixed)
    default <- bam(
      form,
      data = d,
      family = log_logistic(theta),
      method = method,
      nthreads = 1
    )
    check_default(default, f)
    if (method == "fREML") ordinary <- f
  }
  f <- bam(
    form,
    data = d,
    family = log_logistic(theta),
    method = "fREML",
    discrete = TRUE,
    scale = 1,
    nthreads = 1
  )
  default <- bam(
    form,
    data = d,
    family = log_logistic(theta),
    method = "fREML",
    discrete = TRUE,
    nthreads = 1
  )
  check_default(default, f)
  check(f, "fREML", fixed)
  expect_numeric_equal(
    fitted(f),
    fitted(ordinary),
    tolerance = 0.005,
    info = paste("fixed", fixed)
  )
  expect_numeric_equal(
    f$family$getTheta(TRUE),
    ordinary$family$getTheta(TRUE),
    tolerance = 0.005,
    info = paste("fixed", fixed)
  )
  f <- bam(
    form,
    data = d,
    family = log_logistic(theta),
    method = "NCV",
    discrete = TRUE,
    scale = 1,
    nthreads = 1
  )
  check(f, "NCV", fixed)
  default <- bam(
    form,
    data = d,
    family = log_logistic(theta),
    method = "NCV",
    discrete = TRUE,
    nthreads = 1
  )
  check_default(default, f)
}

# Explicit singletons reproduce leave-one-out. Groups of four reverse
# the order of predictions to expose incorrect indexing of the offsets.
nei <- list(a = seq_len(n), ma = seq_len(n), d = seq_len(n), md = seq_len(n))
f <- gam(form, data = d, family = log_logistic(), method = "NCV", nei = nei)
expect_numeric_equal(coef(f), coef(loo), tolerance = 1e-5)
expect_numeric_equal(f$sp, loo$sp, tolerance = 1e-5)
grouped <- list(
  a = seq_len(n),
  ma = seq.int(4L, n, 4L),
  d = as.vector(apply(matrix(seq_len(n), 4L), 2L, rev)),
  md = seq.int(4L, n, 4L)
)
for (theta in list(NULL, 0.25)) {
  f <- gam(
    form,
    data = d,
    family = log_logistic(theta),
    method = "NCV",
    nei = grouped
  )
  check(f, "NCV", !is.null(theta))
  f <- bam(
    form,
    data = d,
    family = log_logistic(theta),
    method = "NCV",
    discrete = TRUE,
    nei = grouped,
    scale = 1,
    nthreads = 1
  )
  check(f, "NCV", !is.null(theta))
  default <- bam(
    form,
    data = d,
    family = log_logistic(theta),
    method = "NCV",
    discrete = TRUE,
    nei = grouped,
    nthreads = 1
  )
  check_default(default, f)
}

# Reusing a constructor must not mutate previous models or the template.
for (engine in c("gam", "bam", "discrete")) {
  template <- log_logistic()
  fit <- function(dat) {
    if (engine == "gam") {
      gam(form, data = dat, family = template, method = "REML")
    } else {
      bam(
        form,
        data = dat,
        family = template,
        method = "fREML",
        discrete = engine == "discrete",
        nthreads = 1
      )
    }
  }
  a <- fit(d)
  old <- a$family$getTheta()
  oldll <- logLik(a)
  dd <- d
  dd$y <- d$y^1.5
  b <- fit(dd)
  expect_numeric_equal(
    a$family$getTheta(),
    old,
    tolerance = 1e-5,
    info = paste("engine", engine)
  )
  expect_numeric_equal(
    logLik(a),
    oldll,
    tolerance = 1e-5,
    info = paste("engine", engine)
  )
  expect_numeric_equal(
    template$getTheta(TRUE),
    0.25,
    tolerance = 1e-5,
    info = paste("engine", engine)
  )
}
