source(
  system.file(
    "tinytest",
    "helpers-zoibetals.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Give each active predictor a separate smooth. EFS estimates all
# penalties jointly. The alternative fixes all of them at 0.5.
for (mode in modes) {
  dat <- samples[[mode]]
  f <- zoibetals(mode)
  q <- f$nlp
  smooth <- c(
    list(y ~ s(x, k = 5), ~ s(z, k = 5)),
    rep(list(~ s(z, k = 5)), q - 2L)
  )
  bs <- gam(smooth, family = f, data = dat, method = "REML", optimizer = "efs")
  expect_true(all(is.finite(bs$sp)), info = mode)
  expect_true(all(bs$sp > 0), info = mode)
  expect_true(bs$outer.info$conv == "full convergence", info = mode)
  expect_true(
    all(is.finite(predict_zoibetals(bs, se.fit = TRUE)$se.fit)),
    info = mode
  )
  # With all penalties fixed the fit is valid, but a mix of fixed
  # and estimated penalties is unsupported.
  G <- gam(smooth, family = f, data = dat, method = "REML", fit = FALSE)
  fixed <- gam(G = G, sp = rep(0.5, q), method = "REML")
  expect_true(all(is.finite(coef(fixed))), info = mode)
  expect_error(
    gam(G = G, sp = c(0.5, rep(-1, q - 1)), method = "REML"),
    "all smoothing parameters",
    info = mode
  )
}

# Smooth EFS offsets must agree between fitting likelihood and prediction.
dat <- samples[["both"]]
prediction <- getFromNamespace(".bi_prediction", "inlaws")
for (j in 1:4) {
  dat[[paste0("off", j)]] <- sin(dat$x * j) / 5
}
bs <- gam(
  list(
    y ~ s(x, k = 5) + offset(off1),
    ~ z + offset(off2),
    ~ s(z, k = 5) + offset(off3),
    ~ z + offset(off4)
  ),
  data = dat,
  family = zoibetals(),
  method = "REML"
)
expect_close(predict(bs, type = "link"), bs$linear.predictors, 1e-8)
reference <- prediction(predict(bs, type = "link"), c("p0", "p1"))$fit
ii <- dat$y > 0 & dat$y < 1
ll <- log(reference[, "p0"])
ll[dat$y == 1] <- log(reference[dat$y == 1, "p1"])
ll[ii] <- log(reference[ii, "pI"]) +
  dbeta(
    dat$y[ii],
    reference[ii, "mu"] * reference[ii, "phi"],
    (1 - reference[ii, "mu"]) * reference[ii, "phi"],
    log = TRUE
  )
expect_close(sum(ll), as.numeric(logLik(bs)), 1e-8)

# Linking the two penalties in the same predictor is unsupported.
expect_error(
  gam(
    list(y ~ s(x, k = 5, id = 1) + s(z, k = 5, id = 1), ~1, ~1, ~1),
    data = dat,
    family = zoibetals(),
    method = "REML"
  ),
  "all smoothing parameters"
)
