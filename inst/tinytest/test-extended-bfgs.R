source("helpers-weibull-models.R", local = TRUE)
source("helpers-extended-models.R", local = TRUE)

bfgs <- c("outer", "bfgs")
msg <- "BFGS.*single fixed smoothing parameter"

# Fixing sp at one inside the smooth leaves a zero log offset. The
# smoothing parameter map still has one penalty and no free parameters.
expect_error(
  gam(y ~ s(x, k = 5, sp = 1), data = d, family = weibull(),
      method = "REML", optimizer = bfgs),
  paste0(msg, ".*REML or ML.*Newton.*omit nei")
)

# Reusing G can fix sp at fit time. NCV, QNCV and supplementary scores
# select BFGS even when the requested optimizer is the default Newton.
G <- gam(form, data = d, family = weibull(), fit = FALSE)
for (method in c("NCV", "QNCV")) {
  expect_error(gam(G = G, sp = 0.25, method = method), msg, info = method)
}
expect_error(gam(G = G, sp = 0.25, method = "ML", nei = list(jackknife = FALSE)),
             msg)

# The same setup works with Newton or a free smoothing parameter.
for (method in c("REML", "ML")) {
  fit <- gam(G = G, sp = 0.25, method = method)
  expect_equal(unname(fit$full.sp), 0.25)
  expect_identical(fit$outer.info$conv, "full convergence")
}
fit <- gam(G = G, method = "REML", optimizer = bfgs)
expect_length(fit$sp, 1L)
fit <- gam(form, data = d, family = weibull(1.6), sp = 0.25, method = "NCV")
expect_true(is.finite(fit$NCV))

# Both zero penalties and two penalties sharing one fixed sp are safe.
fit <- gam(y ~ x, data = d, family = weibull(), method = "REML", optimizer = bfgs)
expect_true(is.finite(fit$gcv.ubre))
fit <- gam(y ~ s(x, k = 5, id = 1) + s(a, k = 5, id = 1), data = d,
           family = weibull(), sp = 0.25, method = "REML", optimizer = bfgs)
expect_equal(unname(fit$full.sp), c(0.25, 0.25))

# The GP-1 curvature restriction takes precedence until singleton
# deletions are supported. After that the same fit reaches the BFGS guard.
dat <- extended_data("gpoisson")
reason <- if (packageVersion("mgcv") < "1.9.6") "NCV/QNCV is unavailable" else msg
expect_error(
  gam(y ~ s(x, k = 5), data = dat, family = gpoisson(), sp = 0.25, method = "NCV"),
  reason
)
