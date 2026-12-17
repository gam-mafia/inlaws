source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)
source(
  system.file(
    "tinytest",
    "helpers-scatlss-models.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Cross-check Newton and BFGS. Leave out single observations and then
# triples to check both exact and quadratic neighbourhood criteria.
newton <- gam(form, data = d, family = f, method = "REML")
check(newton, "REML")
bfgs <- gam(
  form,
  data = d,
  family = f,
  method = "REML",
  optimizer = c("outer", "bfgs")
)
check(bfgs, "REML")
expect_numeric_equal(coef(newton), coef(bfgs), tolerance = 0.003)
for (method in c("NCV", "QNCV")) {
  check(gam(form, data = d, family = f, method = method), method)
}
nei <- list(
  a = seq_len(n),
  ma = seq.int(3L, n, 3L),
  d = as.vector(apply(matrix(seq_len(n), 3L), 2L, rev)),
  md = seq.int(3L, n, 3L),
  jackknife = FALSE
)
for (method in c("NCV", "QNCV")) {
  check(gam(form, data = d, family = f, method = method, nei = nei), method)
}

# NCV diagnostics requested during REML also bypass the unrelated extended guard.
r <- gam(form, data = d, family = f, method = "REML", nei = nei)
check(r, "REML")
expect_true(is.finite(r$NCV))

# Fix scale and degrees of freedom across observations using intercepts.
for (opt in c("newton", "bfgs")) {
  g <- gam(
    list(y ~ s(x, k = 6), ~1, ~1),
    data = d,
    family = f,
    method = "REML",
    optimizer = c("outer", opt)
  )
  check(g, "REML")
  expect_length(
    unique(fitted(g)[, 3]),
    1L,
    info = paste("opt", paste(opt, collapse = ","))
  )
}
smooth <- gam(
  list(y ~ s(x, k = 5), ~ s(z, k = 4), ~ s(x, k = 4)),
  data = d,
  family = f,
  method = "REML"
)
check(smooth, "REML")
d$w <- rep(c(0, 1, 2), length.out = n)
forms <- list(y ~ x + offset(a), ~ z + offset(b), ~ 1 + offset(c))

# Missing rows in responses, predictors, offsets and weights remain aligned
# after subset selection. Compare with the explicitly cleaned model frame.
d$x[4] <- NA
d$y[7] <- NA
d$c[8] <- NA
d$w[9] <- NA
subset <- seq_len(n) %% 3 != 0
keep <- subset & complete.cases(d)

# Default leave-one-out neighbourhoods are constructed after row omission.
missing_form <- list(
  y ~ s(x, k = 6) + offset(a),
  ~ z + offset(b),
  ~ 1 + offset(c)
)
for (method in c("NCV", "QNCV")) {
  omitted <- gam(
    missing_form,
    data = d,
    weights = w,
    subset = subset,
    na.action = na.exclude,
    family = f,
    method = method
  )
  explicit <- gam(
    missing_form,
    data = d[keep, ],
    weights = w,
    family = f,
    method = method
  )
  expect_true(omitted$method == method, info = paste("method", method))
  expect_true(explicit$method == method, info = paste("method", method))
  expect_identical(
    omitted$outer.info$conv,
    "full convergence",
    info = paste("method", method)
  )
  expect_numeric_equal(
    coef(omitted),
    coef(explicit),
    tolerance = 1e-6,
    info = paste("method", method)
  )
  expect_numeric_equal(
    logLik(omitted),
    logLik(explicit),
    tolerance = 1e-8,
    info = paste("method", method)
  )
}

# Check both criteria with explicit groups built from the complete cases.
nclean <- sum(keep)
groups <- list(
  a = seq_len(nclean),
  ma = pmin(seq.int(3L, nclean + 2L, 3L), nclean),
  d = seq_len(nclean),
  md = pmin(seq.int(3L, nclean + 2L, 3L), nclean),
  jackknife = FALSE
)
for (method in c("NCV", "QNCV")) {
  complete <- gam(
    missing_form,
    data = d[keep, ],
    weights = w,
    family = f,
    method = method,
    nei = groups
  )
  expect_true(complete$method == method, info = paste("method", method))
  expect_identical(
    complete$outer.info$conv,
    "full convergence",
    info = paste("method", method)
  )
}

# Shared preprocessing allows correctly adjusted whole-group omissions,
# preserving the original optimizer hook and all three predictor offsets.
grouped <- function(n) {
  list(
    a = seq_len(n),
    ma = seq.int(3L, n, 3L),
    d = as.vector(apply(matrix(seq_len(n), 3L), 2L, rev)),
    md = seq.int(3L, n, 3L),
    jackknife = FALSE
  )
}
whole <- complete_data
whole$x[1:3] <- NA
clean_whole <- whole[complete.cases(whole), ]
for (method in c("NCV", "QNCV", "REML")) {
  fit <- gam(
    form,
    data = whole,
    family = f,
    method = method,
    nei = grouped(nrow(whole))
  )
  rebuilt <- gam(
    form,
    data = clean_whole,
    family = f,
    method = method,
    nei = grouped(nrow(clean_whole))
  )
  for (model in list(fit, rebuilt)) {
    expect_true(model$method == method, info = paste("method", method))
    expect_identical(
      model$optimizer,
      c("outer", "bfgs"),
      info = paste("method", method)
    )
    expect_identical(
      model$outer.info$conv,
      "full convergence",
      info = paste("method", method)
    )
    expect_true(all(is.finite(model$Vp)), info = paste("method", method))
    expect_true(is.finite(model$gcv.ubre), info = paste("method", method))
    expect_true(is.finite(model$NCV), info = paste("method", method))
  }
  expect_numeric_equal(
    coef(fit),
    coef(rebuilt),
    tolerance = 1e-5,
    info = paste("method", method)
  )
  expect_numeric_equal(
    fit$NCV,
    rebuilt$NCV,
    tolerance = 1e-5,
    info = paste("method", method)
  )
}
