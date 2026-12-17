source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-weibull-models.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)
single <- d
set.seed(78)
n <- 220L
d <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.1, 0.1),
  b = runif(n, -0.1, 0.1),
  w = rep(c(0, 0.75, 1, 1.25), length.out = n)
)
f <- weibulls()
d$y <- f$rd(cbind(exp(sin(6 * d$x) + d$a), exp(0.4 + cos(6 * d$z) * 0.5 + d$b)))
forms <- list(form, ~ s(z, k = 6) + offset(b))

# Check smooth and constant shape under Newton, BFGS and EFS.
for (model in list(forms, list(form, ~1))) {
  for (optimizer in list(c("outer", "newton"), c("outer", "bfgs"), "efs")) {
    g <- gam(
      model,
      data = d,
      weights = w,
      family = f,
      method = "REML",
      optimizer = optimizer
    )
    check(g, "REML", optimizer)
  }
}

# Distinct deletion and prediction groups, repeated prediction rows, both
# offsets, non-unit gamma, and optimization of two smoothing parameters.
nei <- list(
  a = seq_len(n),
  ma = seq.int(4L, n, by = 4L),
  d = rep(seq.int(3L, n, by = 4L), each = 2L),
  md = seq.int(2L, n / 2L, by = 2L),
  jackknife = FALSE
)
for (method in c("NCV", "QNCV")) {
  loo <- gam(forms, data = d, weights = w, family = f, method = method)
  check(loo, method, c("outer", "bfgs"))
  g <- gam(
    forms,
    data = d,
    weights = w,
    family = f,
    method = method,
    nei = nei,
    gamma = 1.2
  )
  check(g, method, c("outer", "bfgs"))
  cv <- attr(g$gcv.ubre, "eta.cv")
  i <- nei$d
  eta <- g$linear.predictors[i, , drop = FALSE]
  ell <- eval_weibull(d$y[i], eta[, 1L], eta[, 2L], 2L)
  if (method == "NCV") {
    cv_ell <- reference(d$y[i], exp(cv[, 1L]), exp(cv[, 2L]))
  } else {
    delta <- cv - eta
    cv_ell <- ell[, 1L] +
      rowSums(ell[, 2:3] * delta) +
      0.5 *
        rowSums(
          ell[, 4:6] *
            cbind(delta[, 1L]^2, 2 * delta[, 1L] * delta[, 2L], delta[, 2L]^2)
        )
  }
  expect_numeric_equal(
    g$gcv.ubre,
    -sum(d$w[i] * (ell[, 1L] + 1.2 * (cv_ell - ell[, 1L]))),
    tolerance = 1e-7,
    info = paste("method", method)
  )
}
d <- single
n <- nrow(d)

# Estimate shape or hold it at 1.6. Verify each supported optimiser,
# then compare ordinary and discrete BAM and their default scales.
for (shape in list(NULL, 1.6)) {
  shape_label <- if (is.null(shape)) "estimated shape" else "fixed shape"
  f <- weibull(shape)
  for (opt in list(
    c("outer", "newton"),
    c("outer", "bfgs"),
    "efs",
    c("outer", "nlm"),
    c("outer", "optim")
  )) {
    label <- paste(shape_label, tail(opt, 1))
    g <- gam(
      form,
      data = d,
      weights = w,
      family = f,
      method = "REML",
      optimizer = opt
    )
    check(g, "REML", opt, general = FALSE)
    if (identical(opt, c("outer", "nlm"))) {
      expect_true(
        g$outer.info$code %in% 1:2,
        info = label
      )
    }
    if (identical(opt, c("outer", "optim"))) {
      expect_true(
        g$outer.info$convergence == 0L,
        info = label
      )
    }
    if (!is.null(shape)) {
      expect_numeric_equal(
        g$family$getTheta(TRUE),
        shape,
        tolerance = 1e-7,
        info = label
      )
    }
  }
  g <- gam(
    form,
    data = d,
    weights = w,
    subset = w > 0,
    family = f,
    method = "ML"
  )
  check(g, "ML", c("outer", "newton"), general = FALSE)
  grouped <- list(
    a = seq_len(n),
    ma = seq.int(3L, n, by = 3L),
    d = seq_len(n),
    md = seq.int(3L, n, by = 3L),
    jackknife = FALSE
  )
  for (method in c("NCV", "QNCV")) {
    for (groups in list(NULL, grouped)) {
      deletion <- if (is.null(groups)) "leave-one-out" else "triples"
      label <- paste(shape_label, method, deletion)
      g <- gam(
        form,
        data = d,
        weights = w,
        family = f,
        method = method,
        optimizer = c("outer", "bfgs"),
        nei = groups
      )
      check(g, method, c("outer", "bfgs"), general = FALSE)
      cv <- attr(g$gcv.ubre, "eta.cv")
      k <- g$family$getTheta(TRUE)
      if (method == "NCV") {
        ell <- reference(d$y, exp(cv), k)
      } else {
        eta <- g$linear.predictors
        at <- eval_weibull(d$y, eta, log(k), 2L)
        delta <- cv - eta
        ell <- at[, 1L] + at[, 2L] * delta + 0.5 * at[, 4L] * delta^2
      }
      expect_numeric_equal(
        g$gcv.ubre,
        -sum(d$w * ell),
        tolerance = 1e-7,
        info = label
      )
    }
  }
  for (method in c("REML", "ML", "fREML")) {
    label <- paste(shape_label, "BAM", method)
    opt <- if (method == "fREML") c("perf", "newton") else c("outer", "newton")
    g <- bam(
      form,
      data = d,
      weights = w,
      family = f,
      method = method,
      scale = 1
    )
    check(g, method, opt, general = FALSE)
    expect_true(
      is.null(g$dinfo),
      info = label
    )
    expect_true(
      !g$scale.estimated,
      info = label
    )
    if (method == "fREML") ordinary <- g
  }
  for (method in c("fREML", "NCV")) {
    label <- paste(shape_label, "discrete BAM", method)
    g <- bam(
      form,
      data = d,
      weights = w,
      family = f,
      method = method,
      discrete = TRUE,
      scale = 1
    )
    check(g, method, c("perf", "chol"), general = FALSE)
    expect_true(
      !is.null(g$dinfo),
      info = label
    )
    expect_true(
      isTRUE(g$mgcv.conv),
      info = label
    )
    expect_true(
      !g$scale.estimated,
      info = label
    )
    if (method == "fREML") {
      expect_numeric_equal(
        fitted(g),
        fitted(ordinary),
        tolerance = 0.005,
        info = label
      )
    }
    default <- bam(
      form,
      data = d,
      weights = w,
      family = f,
      method = method,
      discrete = TRUE
    )
    expect_numeric_equal(
      coef(default),
      coef(g),
      tolerance = 1e-7,
      info = label
    )
    expect_numeric_equal(
      default$family$getTheta(),
      g$family$getTheta(),
      tolerance = 1e-7,
      info = label
    )
    expect_numeric_equal(
      default$gcv.ubre,
      g$gcv.ubre,
      tolerance = 1e-7,
      info = label
    )
    expect_true(
      default$sig2 == 1,
      info = label
    )
    expect_true(
      !is.null(default$dinfo),
      info = label
    )
    expect_identical(
      default$method,
      method,
      info = label
    )
  }
  expect_numeric_equal(
    f$getTheta(TRUE),
    if (is.null(shape)) 1 else shape,
    tolerance = 1e-7,
    info = paste("shape", shape)
  )
}
