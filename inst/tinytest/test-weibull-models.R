source("helpers.R", local = TRUE)
source("helpers-weibull-models.R", local = TRUE)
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

# Estimate two separate smooths. The weekly tests compare alternative
# optimisers and repeat the comparison with constant shape.
reml <- gam(forms, data = d, weights = w, family = f, method = "REML")
check(reml, "REML", c("outer", "newton"))
expect_identical(colnames(fitted(reml)), c("mu", "k"))

# Integer replication, zero rows, and agreement with the single-predictor
# likelihood at matched mean and fixed shape. Compare REML only within fits

# that handle the shape parameter in the same way.
d$w <- rep(c(0, 1, 2, 3), length.out = n)
replicated <- d[rep(seq_len(n), d$w), ]
model <- list(y ~ x + offset(a), ~1)
g <- gam(model, data = d, weights = w, family = f)
replicated <- gam(model, data = replicated, family = f)
expect_numeric_equal(coef(g), coef(replicated), tolerance = 1e-5)
p <- fitted(g)
fixed <- weibull(p[1L, 2L])
expect_numeric_equal(
  logLik(g),
  -fixed$aic(d$y, p[, 1L], wt = d$w, dev = 0) / 2,
  tolerance = 1e-7
)
expect_numeric_equal(
  g$deviance,
  sum(fixed$dev.resids(d$y, p[, 1L], d$w)),
  tolerance = 1e-7
)
expect_numeric_equal(fixed$cdf(d$y, p[, 1L]), f$cdf(d$y, p), tolerance = 1e-7)

if ("scasm" %in% getNamespaceExports("mgcv")) {
  set.seed(34)
  m <- 260L
  dat <- data.frame(
    x = runif(m),
    z = runif(m),
    a = runif(m, -0.1, 0.1),
    b = runif(m, -0.1, 0.1),
    w = rep(c(0, 0.75, 1, 1.25), length.out = m)
  )
  # The data-generating curve turns down, so the increasing constraint binds.
  dat$y <- f$rd(cbind(
    exp(2 * dat$x - 3 * pmax(dat$x - 0.55, 0) + dat$a),
    exp(0.5 + 0.7 * dat$z + dat$b)
  ))
  constrained <- list(
    y ~ s(x, bs = "sc", xt = "m+", k = 8) + offset(a),
    ~ z + offset(b)
  )
  g <- mgcv::scasm(constrained, data = dat, weights = w, family = f)
  check(g, "REML", "EFS")
  expect_numeric_equal(g$gcv.ubre, -g$laml, tolerance = 1e-7)
  expect_true(nrow(g$Ain) > 0L)
  expect_true(length(attr(coef(g), "active")) > 0L)
  expect_true(all(drop(g$Ain %*% coef(g)) >= g$bin - 1e-8))
  at <- data.frame(x = seq(0, 1, length.out = 401), z = 0.5, a = 0, b = 0)
  rp <- predict(g, newdata = at, type = "response", se.fit = TRUE)
  expect_true(all(diff(rp$fit[, 1L]) >= -1e-8))
  expect_true(all(is.finite(rp$se.fit)))
}

# Return to the single-predictor data to check input errors and shape one.
d <- single
if (packageVersion("mgcv") <= "1.9.5") {
  expect_error(
    gam(form, data = d, weights = w, family = weibull(), method = "ML"),
    "zero weights"
  )
}
expect_error(bam(form, data = d, family = weibull(), scale = 2), "fixed at one")
expect_error(gam(form, data = d, family = weibull(), scale = 2), "fixed at one")
expect_error(
  gam(list(form, ~1), data = d, family = weibulls(), scale = 2),
  "fixed at one"
)
for (response in list(c(0, 1), c(-1, 1), c(1, Inf), cbind(1:3, 1:3))) {
  expect_error(gam(response ~ 1, family = weibull()), "positive, uncensored")
  expect_error(
    gam(list(response ~ 1, ~1), family = weibulls()),
    "positive, uncensored"
  )
}

# At fixed shape one the single-predictor fit is the Gamma fit at scale one.
g <- gam(form, data = d, weights = w, family = weibull(1), method = "REML")
gamma_fit <- gam(
  form,
  data = d,
  weights = w,
  family = Gamma(link = "log"),
  method = "REML",
  scale = 1
)
expect_numeric_equal(coef(g), coef(gamma_fit), tolerance = 1e-5)
expect_numeric_equal(
  logLik(g),
  sum(d$w * dexp(d$y, rate = 1 / fitted(g), log = TRUE)),
  tolerance = 1e-7
)

if (requireNamespace("gratia", quietly = TRUE)) {
  has_factory <- any(vapply(
    ls(asNamespace("gratia"), all.names = TRUE),
    function(nm) {
      obj <- get(nm, asNamespace("gratia"))
      is.function(obj) &&
        any(grepl("gratia_diagnostics", deparse(body(obj)), fixed = TRUE))
    },
    logical(1)
  ))
  if (has_factory) {
    for (fit in list(g, reml)) {
      pit <- gratia::quantile_residuals(fit, type = "pit", seed = 21)
      expect_length(pit, length(fit$y))
      expect_true(all(pit >= 0 & pit <= 1))
      expect_inherits(
        gratia::qq_plot(
          fit,
          method = "simulate",
          type = "deviance",
          n_simulate = 3,
          seed = 21
        ),
        "ggplot"
      )
      expect_inherits(
        gratia::worm_plot(
          fit,
          method = "simulate",
          type = "pearson",
          n_simulate = 3,
          seed = 21
        ),
        "ggplot"
      )
    }
  }
}
