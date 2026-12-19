source("helpers-general-families.R", local = TRUE)

# A non-unit external scale can change the stored scale without changing
# the likelihood or coefficient covariance. Check every general family,
# including constructors derived from another family.
dat <- data.frame(y = 1:12, x = seq_len(12) / 12)
for (fam in families) {
  nr <- if (fam$family == "hurdle_cumulative") 2L else fam$nlp
  formulas <- c(list(y ~ x), rep(list(~ 1), nr - 1L))
  label <- paste(fam$family, nr)
  expect_equal(fam$scale, 1, info = label)
  expect_error(
    gam(formulas, family = fam, data = dat, scale = 2, fit = FALSE),
    "likelihood scale is fixed at one", info = label
  )
  setup <- gam(formulas, family = fam, data = dat, fit = FALSE)
  expect_error(gam(G = setup, scale = 2), "likelihood scale is fixed at one",
               info = label)
}

# Reusing a setup skips presetup. The scale and optimizer in the fitting
# call must be checked, even if they differ from the original setup.
set.seed(42)
n <- 180L
dat <- data.frame(x = runif(n), z = runif(n))
dat$y <- rnbinom(n, mu = exp(1 + sin(2 * pi * dat$x)),
                 size = exp(0.4 + sin(2 * pi * dat$z)))
linear <- list(y ~ x, ~ z)
G <- gam(linear, family = nbls(), data = dat, fit = FALSE)
expect_error(gam(G = G, scale = 0.5), "likelihood scale is fixed at one")
for (scale in c(0, -1, 1)) {
  fit <- gam(G = G, method = "REML", scale = scale)
  expect_equal(fit$scale, 1)
  expect_equal(fit$sig2, 1)
  expect_false(fit$scale.estimated)
}

if ("scasm" %in% getNamespaceExports("mgcv")) {
  shape <- list(y ~ s(x, bs = "sc", xt = "m+", k = 5), ~ 1)
  G <- mgcv::scasm(shape, family = nbls(), data = dat, fit = FALSE)
  expect_error(mgcv::scasm(G = G, scale = 2), "likelihood scale is fixed at one")
}

# An id shared within one predictor creates a single smoothing parameter
# for two penalties. A fixed parameter equal to 1 has a zero log offset
# and can only be detected from the smoothing parameter map.
two <- list(y ~ s(x, k = 5), ~ s(z, k = 5))
linked <- list(y ~ s(x, k = 5, id = 1) + s(z, k = 5, id = 1), ~ 1)
msg <- "all smoothing parameters free and unlinked, or all fixed"
expect_error(
  gam(two, family = nbls(), data = dat, method = "REML",
      optimizer = "efs", sp = c(-1, 1e3)),
  msg
)
for (fam in list(nbls(), zinb(), zanb())) {
  extra <- if (fam$nlp == 3L) list(~ 1)
  G <- gam(c(two, extra), data = dat, family = fam, fit = FALSE)
  expect_length(G$sp, 2L)
  expect_error(
    gam(G = G, method = "REML", optimizer = "efs", sp = c(-1, 1)),
    msg, info = fam$family
  )
  tied <- gam(c(linked, extra), data = dat, family = fam, fit = FALSE)
  expect_length(tied$sp, 1L)
  expect_equal(dim(tied$L), c(2L, 1L))
  expect_error(gam(G = tied, method = "REML", optimizer = "efs"),
               msg, info = fam$family)
}
