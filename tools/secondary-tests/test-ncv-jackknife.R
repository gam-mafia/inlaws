source(system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
       local = TRUE)

# A constant shift is absorbed by the intercept. On the original failing
# fit, the criterion was stable but a standard error rose from 1.5 to 7.4.
set.seed(42)
n <- 120L
i <- seq_len(n)
dat <- data.frame(x = runif(n), z = runif(n))
dat$off <- 0.4 * dat$x
dat$y <- rnbinom(n, mu = exp(1 + sin(2 * pi * dat$x) + dat$off), size = 3)
nei <- list(a = as.vector(rbind(i, c(i[-1], 1L))), ma = 2L * i, d = i, md = i)
fit <- function(data, neighbours, method) {
  gam(list(y ~ s(x, k = 5) + offset(off), ~ z), family = nbls(),
      data = data, method = method, nei = neighbours)
}

for (method in c("NCV", "QNCV")) {
  for (route in c("off", "direct", "loo")) {
    groups <- switch(route, off = c(nei, list(jackknife = FALSE)),
                     direct = c(nei, list(jackknife = TRUE)), loo = NULL)
    label <- paste(method, route)
    model <- fit(dat, groups, method)
    shifted <- fit(transform(dat, off = off + 1), groups, method)
    eta <- attr(model$gcv.ubre, "eta.cv")
    expect_equal(dim(eta), c(n, 2L), info = label)
    expect_identical(is.matrix(attr(model$Ve, "Vp")), route != "off", info = label)
    expect_scaled_equal(eta, attr(shifted$gcv.ubre, "eta.cv"), 1e-5, info = label)
    expect_scaled_equal(fitted(model), fitted(shifted), 1e-5, info = label)
    expect_scaled_equal(model$gcv.ubre, shifted$gcv.ubre, 1e-6, info = label)
    expect_scaled_equal(vcov(model), vcov(shifted), 1e-5, info = label)
  }
}

# A zero offset leaves the automatic non-LOO correction available.
zero <- fit(transform(dat, off = 0), nei, "NCV")
expect_true(is.matrix(attr(zero$Ve, "Vp")))
if (packageVersion("mgcv") >= "1.9.5") {
  expect_scaled_equal(attr(fitted(zero), "fitted.cv"),
                      exp(attr(zero$gcv.ubre, "eta.cv")), 1e-12)
}

# With REML, nei requests a supplementary score only.
reml <- fit(dat, nei, "REML")
expect_true(is.finite(reml$NCV))
expect_null(attr(reml$Ve, "Vp"))
