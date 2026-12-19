source("helpers-extended-models.R", local = TRUE)

dat <- extended_data("gpoisson")
form <- y ~ s(x, k = 5)
rows <- seq_len(nrow(dat))
single <- list(a = rows, ma = rows, d = rows, md = rows, jackknife = FALSE)
# Only the second deletion removes two rows. Predictions still cover every
# row individually, and no jackknife calculation is requested.
multiple <- single
multiple$a <- c(1L, 2L, 3L, rows[-(1:2)])
multiple$ma <- c(1L, rows[-1L] + 1L)

# The converse is permitted once mgcv handles singleton deletions. The
# first group predicts two observations after deleting just row one.
predict_two <- list(a = rows[-2L], ma = seq_len(nrow(dat) - 1L),
                    d = rows, md = rows[-1L], jackknife = FALSE)

version <- packageVersion("mgcv")
reason <- if (version == "1.9.4") {
  "unavailable with mgcv 1.9-4"
} else if (version < "1.9.6") {
  "gpoisson() GAM NCV/QNCV is unavailable"
} else {
  "requires deleting one observation"
}

# A fixed dispersion above one and a free dispersion are both exposed.
# Reusing a setup skips formula processing. A supplementary score during
# REML still uses the GAM deletion code even with jackknife disabled.
for (fam in list(gpoisson(1.7), gpoisson())) {
  G <- gam(form, data = dat, family = fam, fit = FALSE)
  for (method in c("NCV", "QNCV")) {
    expect_error(
      gam(form, data = dat, family = fam, method = method, nei = multiple),
      reason, fixed = TRUE
    )
    expect_error(gam(G = G, method = method, nei = multiple), reason, fixed = TRUE)
    if (version < "1.9.6") {
      expect_error(gam(form, data = dat, family = fam, method = method),
                   reason, fixed = TRUE)
      expect_error(gam(G = G, method = method, nei = single), reason, fixed = TRUE)
    }
  }
  expect_error(gam(G = G, method = "REML", nei = multiple), reason, fixed = TRUE)
  if (version < "1.9.6") {
    expect_error(gam(G = G, method = "REML", nei = single), reason, fixed = TRUE)
  } else {
    fit <- gam(G = G, method = "REML", nei = predict_two)
    expect_identical(fit$method, "REML")
    expect_true(is.finite(fit$NCV))
  }
  expect_identical(gam(G = G, method = "REML")$method, "REML")
}

# Fixed smoothness with estimated dispersion can fail inside mgcv's BFGS
# optimizer. Reject unsafe supplementary scores before that first fit.
G <- gam(form, data = dat, family = gpoisson(-2), sp = 0.25, fit = FALSE)
expect_error(gam(G = G, method = "ML", nei = multiple), reason, fixed = TRUE)

# At exactly unit dispersion the Poisson curvature is nonnegative. The
# existing mgcv 1.9-4 restriction is independent of the Cholesky bug.
# The weekly test-extended-family-discrete.R exercises BAM NCV with
# both fixed and estimated dispersion on the overdispersed model.
if (version != "1.9.4") {
  for (method in c("NCV", "QNCV")) {
    for (nei in list(NULL, multiple)) {
      fit <- gam(form, data = dat, family = gpoisson(1), method = method, nei = nei)
      expect_identical(fit$method, method)
      expect_true(is.finite(fit$NCV))
    }
  }
}
