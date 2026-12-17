source("helpers.R", local = TRUE)
source("helpers-ordinal-ratios.R", local = TRUE)

# Compare both ratio conventions on each link. Perturb one predictor
# at a time to recover all mixed partials through fourth order.
constructor <- list(
  continuation = continuation_ratio,
  stopping = stopping_ratio
)
links <- c("logit", "probit", "cloglog", "loglog", "cauchit")
eta <- cbind(
  seq(-1.5, 0.9, length.out = 12),
  0.3,
  -0.2,
  seq(-0.2, 0.2, length.out = 12)
)
y <- rep(1:4, 3)
wt <- c(0, seq(0.5, 1.5, length.out = 11))
ij <- cbind(seq_along(y), y)
direct <- function(family, eta, deriv = 0L) {
  family$ll(y, NULL, NULL, wt, family, eta = eta, deriv = deriv, ncv = TRUE)
}
derivatives <- getFromNamespace(".ordinal_ratio_derivatives", "inlaws")

for (link in links) {
  prob <- list()
  for (ratio in names(constructor)) {
    fam <- constructor[[ratio]](4, link, discrimination = TRUE)
    ref <- ordinal_prob(eta, link, ratio, discrimination = TRUE)
    p <- fam$probabilities(eta)
    prob[[ratio]] <- p
    expect_numeric_equal(p, ref, tolerance = 2e-13, info = link)
    expect_numeric_equal(
      rowSums(p),
      rep(1, nrow(eta)),
      tolerance = 2e-14,
      info = link
    )
    expect_numeric_equal(
      direct(fam, eta)$l,
      sum(wt * log(ref[ij])),
      tolerance = 2e-13,
      info = link
    )
    z <- derivatives(y, eta, wt, fam, 4L)
    lp <- function(x) wt * log(ordinal_prob(x, link, ratio, TRUE)[ij])
    for (j in seq_len(ncol(eta))) {
      hi <- lo <- eta
      h <- 1e-5
      hi[, j] <- hi[, j] + h
      lo[, j] <- lo[, j] - h
      expect_numeric_equal(
        z$l1[, j],
        (lp(hi) - lp(lo)) / (2 * h),
        tolerance = 3e-08,
        info = paste("link", link, "j", j)
      )
      a <- direct(fam, hi, 3L)
      b <- direct(fam, lo, 3L)
      for (k in seq_len(ncol(eta))) {
        expect_numeric_equal(
          z$l2[, fam$tri$i2[j, k]],
          (a$l1[, k] - b$l1[, k]) / (2 * h),
          tolerance = 3e-08,
          info = paste("link", link, "j", j, "k", k)
        )
        for (m in k:ncol(eta)) {
          num <- (a$l2[, fam$tri$i2[k, m]] - b$l2[, fam$tri$i2[k, m]]) / (2 * h)
          expect_numeric_equal(
            z$l3[, fam$tri$i3[j, k, m]],
            num,
            tolerance = 3e-08,
            info = paste("link", link, "j", j, "k", k)
          )
          for (r in m:ncol(eta)) {
            col <- fam$tri$i3[k, m, r]
            num <- (a$l3[, col] - b$l3[, col]) / (2 * h)
            expect_numeric_equal(
              z$l4[, fam$tri$i4[j, k, m, r]],
              num,
              tolerance = 5e-08,
              info = paste("link", link, "j", j, "k", k, "r", r)
            )
          }
        }
      }
    }
    larger <- eta
    larger[, 1L] <- larger[, 1L] + 0.5
    for (k in 1:3) {
      expect_true(
        all(fam$cdf(k, larger) < fam$cdf(k, eta)),
        info = paste("link", link, "k", k)
      )
      expect_numeric_equal(
        fam$cdf(k, eta),
        rowSums(ref[, seq_len(k), drop = FALSE]),
        tolerance = 1e-6,
        info = paste("link", link, "k", k)
      )
      expect_numeric_equal(
        fam$cdf(k, eta, lower.tail = FALSE),
        rowSums(ref[, (k + 1):4, drop = FALSE]),
        tolerance = 1e-6,
        info = paste("link", link, "k", k)
      )
    }
    q <- fam$qf(0.65, eta)
    expect_true(
      all(fam$cdf(q, eta) >= 0.65 & fam$cdf(q - 1, eta) < 0.65),
      info = link
    )
    expect_numeric_equal(
      fam$qf(log(0.35), eta, lower.tail = FALSE, log.p = TRUE),
      q,
      tolerance = 1e-6,
      info = link
    )
    gd <- fam$gratia_diagnostics(eta, wt, 1, y, eta)
    expect_numeric_equal(
      gd$cdf(y),
      fam$cdf(y, eta),
      tolerance = 1e-6,
      info = link
    )
    expect_numeric_equal(
      gd$cdf_left(y),
      fam$cdf(y - 1L, eta),
      tolerance = 1e-6,
      info = link
    )
    expect_numeric_equal(
      gd$cdf_left(y + 0.5),
      gd$cdf(y),
      tolerance = 1e-6,
      info = link
    )
    expect_numeric_equal(
      gd$cdf(y) - gd$cdf_left(y),
      ref[ij],
      tolerance = 1e-6,
      info = link
    )
    expect_numeric_equal(
      gd$mean,
      ref %*% seq_len(4L),
      tolerance = 1e-6,
      info = link
    )
    expect_numeric_equal(
      gd$variance,
      ref %*% seq_len(4L)^2 - gd$mean^2,
      tolerance = 1e-6,
      info = link
    )
    expect_numeric_equal(
      gd$diagnostic_residuals(y, "response"),
      y - gd$mean,
      tolerance = 1e-6,
      info = link
    )
    expect_numeric_equal(
      gd$diagnostic_residuals(y, "pearson"),
      sqrt(wt) * (y - gd$mean) / sqrt(gd$variance),
      tolerance = 1e-6,
      info = link
    )
    expect_numeric_equal(
      gd$diagnostic_residuals(y, "deviance")^2,
      -2 * wt * log(ref[ij]),
      tolerance = 1e-6,
      info = link
    )
  }
  if (link %in% c("logit", "probit", "cauchit")) {
    expect_numeric_equal(
      prob$continuation,
      prob$stopping,
      tolerance = 2e-13,
      info = link
    )
  } else {
    expect_true(max(abs(prob$continuation - prob$stopping)) > 0.15, info = link)
  }
}
expect_numeric_equal(
  continuation_ratio(4, "cloglog", discrimination = TRUE)$probabilities(eta),
  stopping_ratio(4, "loglog", discrimination = TRUE)$probabilities(eta),
  tolerance = 2e-13
)

# Extreme tails must retain finite log-category probabilities when the
# probabilities are too small to represent on the ordinary scale.
for (ratio in names(constructor)) {
  f <- constructor[[ratio]](3, "cloglog")
  v <- rbind(c(-100, 0), c(100, 0))
  expect_true(all(is.finite(f$probabilities(v, log.p = TRUE))), info = ratio)
  expect_numeric_equal(
    rowSums(f$probabilities(v)),
    c(1, 1),
    tolerance = 1e-14,
    info = ratio
  )
}

set.seed(6094)
f <- continuation_ratio(4, "cloglog", discrimination = TRUE)
sim_eta <- eta[rep(8L, 15000L), , drop = FALSE]
freq <- tabulate(f$rd(sim_eta), nbins = 4L) / nrow(sim_eta)
expect_true(
  max(abs(
    freq -
      ordinal_prob(eta[8L, , drop = FALSE], "cloglog", "continuation", TRUE)
  )) <
    0.012
)

# The unpenalized continuation fit is equivalent to a binomial fit on
# the independently expanded risk set, including offsets and prior weights.
set.seed(5204)
n <- 450L
d <- data.frame(
  x = runif(n, -1, 1),
  a = runif(n, -0.25, 0.25),
  w = rep(c(0, 0.7, 1, 1.4), length.out = n)
)
d$y <- make_y(ordinal_prob(
  cbind(-0.55 + 0.7 * d$x + d$a, -0.3, 0.3),
  "cloglog",
  "continuation"
))
parametric <- gam(
  list(y ~ x + offset(a), ~1, ~1),
  data = d,
  weights = w,
  family = continuation_ratio(4, "cloglog"),
  method = "REML"
)
risk <- do.call(
  rbind,
  lapply(1:3, function(j) {
    at <- d$y >= j
    data.frame(
      stage = j,
      advance = d$y[at] > j,
      x = d$x[at],
      a = d$a[at],
      w = d$w[at]
    )
  })
)
ref <- suppressWarnings(glm(
  advance ~ factor(stage) + x + offset(a),
  data = risk,
  family = binomial("cloglog"),
  weights = w,
  control = glm.control(epsilon = 1e-12)
))
fit_eta <- parametric$linear.predictors
at <- unlist(lapply(1:3, function(j) which(d$y >= j)))
tau <- cbind(-1, fit_eta[, -1L, drop = FALSE])
expect_numeric_equal(
  1 - exp(-exp(fit_eta[at, 1L] - tau[cbind(at, risk$stage)])),
  fitted(ref),
  tolerance = 2e-05
)

# Binary models keep one predictor and reproduce the corresponding GLM.
d$binary <- 1L + (d$y > 1L)
fit <- gam(
  binary ~ x + offset(a),
  data = d,
  family = stopping_ratio(2, "probit")
)
# The sign of the offset is reversed when modeling the probability of stopping.
ref <- glm(
  I(binary == 1L) ~ x + offset(-a),
  data = d,
  family = binomial("probit")
)
expect_numeric_equal(
  predict(fit, type = "response")[, 1L],
  fitted(ref),
  tolerance = 2e-05
)

# Use REML to estimate a location smooth alongside varying discrimination.
reml <- fit_stopping("REML")

# Delta-method probability errors propagate the full coefficient covariance,
# including covariance between the smooth, thresholds and discrimination.
nd <- stopping_data[which(used)[1:3], ]
X <- predict(reml, nd, type = "lpmatrix")
jp <- attr(X, "lpi")
eta_nd <- predict(reml, nd, type = "link")
coef_prob <- function(beta) {
  shift <- beta - coef(reml)
  adjustment <- vapply(
    jp,
    function(j) drop(X[, j, drop = FALSE] %*% shift[j]),
    numeric(nrow(nd))
  )
  ordinal_prob(eta_nd + adjustment, "cloglog", "stopping", TRUE)
}
gradient <- vapply(
  seq_along(coef(reml)),
  function(j) {
    high <- low <- coef(reml)
    high[j] <- high[j] + 1e-5
    low[j] <- low[j] - 1e-5
    as.numeric((coef_prob(high) - coef_prob(low)) / 2e-5)
  },
  numeric(4 * nrow(nd))
)
pr <- predict(reml, nd, type = "response", se.fit = TRUE)
expect_numeric_equal(pr$fit, coef_prob(coef(reml)), tolerance = 1e-6)
expect_numeric_equal(
  pr$se.fit,
  sqrt(rowSums((gradient %*% vcov(reml)) * gradient)),
  tolerance = 1e-8
)

# Without a location intercept, with variable thresholds or with a
# discrimination intercept, these models violate identification constraints.
ds <- continuation_data()

expect_error(
  gam(list(y ~ 0 + x, ~1), data = ds, family = continuation_ratio(3)),
  "location formula must have an intercept",
  fixed = TRUE
)
expect_error(
  gam(list(y ~ x, ~z), data = ds, family = continuation_ratio(3)),
  "threshold formula must be ~ 1",
  fixed = TRUE
)
expect_error(
  gam(
    list(y ~ x, ~1, ~z),
    data = ds,
    family = continuation_ratio(3, discrimination = TRUE)
  ),
  "log discrimination formula must exclude a constant",
  fixed = TRUE
)

# Randomised residuals respect the observed CDF jump and omitted rows.
if (requireNamespace("gratia", quietly = TRUE)) {
  # Earlier gratia versions did not consume native distribution factories.
  ns <- asNamespace("gratia")
  has_factory <- any(vapply(
    ls(ns, all.names = TRUE),
    function(name) {
      object <- get(name, ns)
      is.function(object) &&
        any(grepl("gratia_diagnostics", deparse(body(object)), fixed = TRUE))
    },
    logical(1)
  ))
  if (has_factory) {
    gd <- reml$family$gratia_diagnostics(
      fitted(reml),
      reml$prior.weights,
      1,
      reml$y,
      reml$linear.predictors
    )
    pit <- gratia::quantile_residuals(reml, type = "pit", seed = 11)
    quantile <- gratia::quantile_residuals(reml, type = "quantile", seed = 11)
    expect_identical(is.na(pit), !used)
    expect_true(all(is.finite(quantile[used])))
    expect_true(all(pit[used] > gd$cdf_left(reml$y)))
    expect_true(all(pit[used] < gd$cdf(reml$y)))
    expect_numeric_equal(pnorm(quantile[used]), pit[used], tolerance = 1e-6)
    if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
      dharma <- gratia::dharma_residuals(reml, n = 16L, seed = 11)
      expect_identical(is.na(dharma), !used)
      expect_true(all(dharma[used] >= 0 & dharma[used] <= 1))
    }
    plt <- gratia::appraise(
      reml,
      type = "quantile",
      ppcheck = TRUE,
      n_ppc = 3L,
      seed = 11
    )
    expect_inherits(plt, "patchwork")
    # With varying discrimination, ncol(category probabilities) equals the
    # number of predictors. Predictive draws must still use the predictors.
    ppc <- gratia::posterior_predictive_plot(reml, n = 12L, seed = 21L)
    draws <- ppc$data$.response[ppc$data$.draw > 0L]
    freq <- tabulate(draws, nbins = 4L) / length(draws)
    expected <- colMeans(reml$family$probabilities(reml$linear.predictors))
    expect_true(max(abs(freq - expected)) < 0.04)
  }
}
