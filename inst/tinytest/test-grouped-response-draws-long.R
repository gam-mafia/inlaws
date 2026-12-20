source("helpers.R", local = TRUE)
source("helpers-dirmult-smoothing.R", local = TRUE)

# Vary sample sizes independently of the weights. Shuffle both the samples
# and their categories, including the sample with zero case weight.
i <- rep(1:60, each = 3)
dat <- data.frame(site = i, taxon = factor(rep(c("a", "b", "c"), 60)),
                  count = as.vector(t(d$y[1:60, ])), w = d$w[i],
                  off = d$o[i] * c(1, -1, 2), phi_off = d$o[i] / 2)
dat <- dat[sample(nrow(dat)), ]
nd <- dat[dat$site %in% c(2, 5, 7, 9, 15), c("site", "taxon", "off", "phi_off")]
nd <- nd[nrow(nd):1L, ]
nd$off <- -2 * nd$off
nd$phi_off <- nd$phi_off + 0.6
sizes <- c(17, 0, 9, 31, 4)

for (make_family in list(multinomial_long, dirmult_long)) {
  f <- make_family(dat$site, dat$taxon)
  label <- f$family
  dm <- f$nlp == 2L
  form <- count ~ taxon + offset(off)
  if (dm) form <- list(form, ~ offset(phi_off))
  fit <- gam(form, family = f, weights = w, data = dat, method = "REML")
  b <- coef(fit)
  draws <- rbind(b, b + c(-0.6, 0.4, -1)[seq_along(b)])

  # Derive the predictors directly from the formulas. The diagnostic
  # generator reads the total from the counts assigned to each sample.
  reference <- function(beta, data, totals) {
    eta <- c(0, beta[1:2])[as.integer(data$taxon)] + data$off
    if (dm) eta <- cbind(eta, beta[3] + data$phi_off)
    y <- numeric(nrow(data))
    y[!duplicated(data$site)] <- totals
    family <- make_family(data$site, data$taxon)
    family$gratia_diagnostics(eta, 1, 1, y, eta)$rd()
  }

  totals <- drop(rowsum(dat$count, dat$site, reorder = FALSE))
  set.seed(387)
  training <- grouped_response_draws(fit, draws[, rev(seq_along(b))])
  expect_identical(dim(training), c(nrow(dat), 2L), info = label)
  set.seed(387)
  for (j in 1:2) {
    expected <- reference(draws[j, ], dat, totals)
    expect_identical(training[, j], expected, info = label)
  }
  override <- rev(totals)
  override[1L] <- 0
  changed <- grouped_response_draws(fit, rbind(b), totals = override)
  expect_identical(dim(changed), c(nrow(dat), 1L), info = label)
  expect_numeric_equal(rowsum(changed, dat$site, reorder = FALSE), override, 0,
                       info = label)

  set.seed(213)
  new <- grouped_response_draws(fit, unname(draws), nd, sizes, nd$site, nd$taxon)
  expect_identical(dim(new), c(nrow(nd), 2L), info = label)
  expect_numeric_equal(rowsum(new, nd$site, reorder = FALSE), rep(sizes, 2), 0,
                       info = label)
  set.seed(213)
  for (j in 1:2) {
    expected <- reference(draws[j, ], nd, sizes)
    expect_identical(new[, j], expected, info = label)
  }

  simulate_new <- function(data = nd, totals = sizes)
    grouped_response_draws(fit, draws, data, totals, data$site, data$taxon)
  expect_error(simulate_new(totals = NULL), "Supply totals", info = label)
  for (bad in list(sizes[-1], -sizes, sizes + 0.5, sizes * Inf))
    expect_error(simulate_new(totals = bad), "integer per group", info = label)
  expect_error(simulate_new(nd[-1, ]), "one row per category", info = label)
  expect_error(grouped_response_draws(fit, draws, nd, sizes), "group and category",
               info = label)
  expect_error(grouped_response_draws(fit, draws, group = dat$site), "newdata",
               info = label)
  bad <- nd
  bad$off[1] <- NA_real_
  expect_error(simulate_new(bad), "finite predictors", info = label)

  if (dm) {
    bad <- nd
    bad$phi_off[1] <- bad$phi_off[1] + 1
    expect_error(simulate_new(bad), "constant within")

    # Each category has a beta-binomial margin. The case weights scale
    # Pearson residuals but leave the mean and variance unchanged.
    eta <- fitted(fit)
    margins <- f$gratia_diagnostics(eta, dat$w, 1, dat$count, eta)
    p <- exp(eta[, 1]) / ave(exp(eta[, 1]), dat$site, FUN = sum)
    phi <- exp(eta[, 2])
    N <- ave(dat$count, dat$site, FUN = sum)
    variance <- N * p * (1 - p) * (N + phi) / (1 + phi)
    pearson <- sqrt(dat$w) * (dat$count - N * p) / sqrt(variance)
    expect_numeric_equal(margins$mean, N * p, 1e-12)
    expect_numeric_equal(margins$variance, variance, 1e-12)
    p0 <- exp(lbeta(p * phi, (1 - p) * phi + N) - lbeta(p * phi, (1 - p) * phi))
    expect_numeric_equal(margins$cdf(0), p0, 1e-12)
    expect_numeric_equal(margins$cdf_left(1), p0, 1e-12)
    expect_numeric_equal(margins$diagnostic_residuals(dat$count, "pearson"), pearson, 1e-12)
    expect_numeric_equal(residuals(fit, type = "pearson"), pearson, 1e-12)
  }
}
