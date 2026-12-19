source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-pig-models.R",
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
  expect_max_error(coef(default), coef(explicit), tolerance = 1e-8)
  expect_max_error(default$sp, explicit$sp, tolerance = 1e-8)
  expect_max_error(
    default$family$getTheta(TRUE),
    explicit$family$getTheta(TRUE),
    tolerance = 1e-8
  )
  expect_max_error(default$Vp, explicit$Vp, tolerance = 1e-8)
  expect_max_error(default$gcv.ubre, explicit$gcv.ubre, tolerance = 1e-8)
  expect_max_error(default$deviance, explicit$deviance, tolerance = 1e-8)
  expect_max_error(AIC(default), AIC(explicit), tolerance = 1e-8)
  expect_max_error(
    predict(default, type = "response"),
    fitted(explicit),
    tolerance = 1e-8
  )
  expect_max_error(default$sig2, 1, tolerance = 1e-5)
}

# Cross fixed and estimated dispersion with GAM, ordinary BAM and
# discrete BAM. Compare default scale with an explicit unit scale.
for (fixed in c(FALSE, TRUE)) {
  theta <- if (fixed) 0.6 else NULL
  for (method in c("REML", "ML", "NCV", "QNCV")) {
    if (method == "REML" && !fixed) {
      next
    }
    f <- gam(form, data = d, family = pig(theta), method = method)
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
      family = pig(theta),
      method = method,
      scale = 1,
      nthreads = 1
    )
    check(f, method, fixed)
    default <- bam(
      form,
      data = d,
      family = pig(theta),
      method = method,
      nthreads = 1
    )
    check_default(default, f)
    if (method == "fREML") ordinary <- f
  }
  discrete <- bam(
    form,
    data = d,
    family = pig(theta),
    method = "fREML",
    discrete = TRUE,
    scale = 1,
    nthreads = 1
  )
  check(discrete, "fREML", fixed)
  default <- bam(
    form,
    data = d,
    family = pig(theta),
    method = "fREML",
    discrete = TRUE,
    nthreads = 1
  )
  check_default(default, discrete)
  expect_max_error(
    fitted(discrete),
    fitted(ordinary),
    tolerance = 0.005,
    info = paste("fixed", fixed)
  )
  expect_max_error(
    discrete$family$getTheta(TRUE),
    ordinary$family$getTheta(TRUE),
    tolerance = 0.005,
    info = paste("fixed", fixed)
  )
}

# Explicit singleton neighbourhoods match default leave-one-out NCV.
nei <- list(a = seq_len(n), ma = seq_len(n), d = seq_len(n), md = seq_len(n))
f <- gam(form, data = d, family = pig(), method = "NCV", nei = nei)
check(f, "NCV")
expect_max_error(coef(f), coef(loo), tolerance = 1e-5)
expect_max_error(f$sp, loo$sp, tolerance = 1e-5)
expect_max_error(f$gcv.ubre, loo$gcv.ubre, tolerance = 1e-5)
expect_max_error(f$family$getTheta(), loo$family$getTheta(), tolerance = 1e-5)
implicit <- bam(
  form,
  data = d,
  family = pig(),
  method = "NCV",
  discrete = TRUE,
  scale = 1,
  nthreads = 1
)
explicit <- bam(
  form,
  data = d,
  family = pig(),
  method = "NCV",
  nei = nei,
  discrete = TRUE,
  scale = 1,
  nthreads = 1
)
check(implicit, "NCV")
check(explicit, "NCV")
expect_max_error(coef(implicit), coef(explicit), tolerance = 1e-5)
expect_max_error(implicit$sp, explicit$sp, tolerance = 1e-5)
expect_max_error(implicit$gcv.ubre, explicit$gcv.ubre, tolerance = 1e-5)

# Change the deletion sets from singletons to triples. Check GAM and
# both default and explicit scale for discrete BAM.
nei$ma <- seq.int(3, n, 3)
nei$md <- nei$ma
for (fixed in c(FALSE, TRUE)) {
  theta <- if (fixed) 0.6 else NULL
  f <- gam(form, data = d, family = pig(theta), method = "NCV", nei = nei)
  check(f, "NCV", fixed)
  f <- bam(
    form,
    data = d,
    family = pig(theta),
    method = "NCV",
    nei = nei,
    discrete = TRUE,
    scale = 1,
    nthreads = 1
  )
  check(f, "NCV", fixed)
  default <- bam(
    form,
    data = d,
    family = pig(theta),
    method = "NCV",
    nei = nei,
    discrete = TRUE,
    nthreads = 1
  )
  check_default(default, f)
}

# Both bam paths must also isolate templates and previous fitted objects.
for (discrete in c(FALSE, TRUE)) {
  template <- pig(-0.4)
  first <- bam(
    form,
    data = d,
    family = template,
    method = "fREML",
    discrete = discrete,
    scale = 1,
    nthreads = 1
  )
  th <- first$family$getTheta()
  variance <- first$family$variance(fitted(first))
  second <- bam(
    y ~ s(x, k = 4),
    data = d,
    family = template,
    method = "fREML",
    discrete = discrete,
    scale = 1,
    nthreads = 1
  )
  expect_max_error(
    first$family$getTheta(),
    th,
    tolerance = 1e-5,
    info = paste("discrete", discrete)
  )
  expect_max_error(
    first$family$variance(fitted(first)),
    variance,
    tolerance = 1e-5,
    info = paste("discrete", discrete)
  )
  expect_max_error(
    template$getTheta(TRUE),
    0.4,
    tolerance = 1e-5,
    info = paste("discrete", discrete)
  )
  expect_max_error(
    as.numeric(logLik(first)),
    sum(pmf(d$y, fitted(first), th)),
    tolerance = 1e-5,
    info = paste("discrete", discrete)
  )
}

# Exercise genuine binning (fewer discretization points than unique x),
# and ordinary bam block processing, at a moderate data size.
set.seed(27)
large <- data.frame(x = runif(1500))
large$y <- pig(0.6)$rd(exp(0.2 + sin(2 * pi * large$x)))
ordinary <- bam(
  y ~ s(x, k = 6),
  data = large,
  family = pig(0.6),
  method = "fREML",
  scale = 1,
  chunk.size = 200,
  nthreads = 1
)
binned <- bam(
  y ~ s(x, k = 6),
  data = large,
  family = pig(0.6),
  method = "fREML",
  discrete = 50,
  scale = 1,
  nthreads = 1
)
expect_true(isTRUE(ordinary$converged))
expect_true(isTRUE(binned$converged))
expect_max_error(
  predict(ordinary, large, type = "response"),
  predict(binned, large, type = "response"),
  tolerance = 0.02
)
expect_max_error(
  as.numeric(logLik(binned)),
  sum(pmf(large$y, fitted(binned), log(0.6))),
  tolerance = 1e-5
)
