source(system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
       local = TRUE)

have_diagnostics <- requireNamespace("gratia", quietly = TRUE) &&
  exists("extend_family_distribution", asNamespace("gratia"), inherits = FALSE)
have_grouped <- have_diagnostics &&
  exists("grouped_response_context", asNamespace("gratia"), inherits = FALSE)

# Vary the totals and concentration. Shuffle both the groups and categories
# so that restoring a count matrix in the wrong order changes the results.
set.seed(412)
n <- 48L
d <- data.frame(site = rep(seq_len(n), each = 3L),
                taxon = factor(rep(c("c", "a", "b"), n)),
                x = rep(runif(n, -0.5, 0.5), each = 3L),
                off = runif(3L * n, -0.2, 0.2))
d$count <- as.vector(vapply(seq_len(n), function(i) {
  j <- d$site == i
  shape <- c(1, 2, 3) * exp(d$x[j] + d$off[j])
  drop(rmultinom(1, 6L + i %% 7L, rgamma(3L, shape)))
}, integer(3L)))
d <- d[sample(nrow(d)), ]
total <- ave(d$count, d$site, FUN = sum)
form <- count ~ taxon + offset(off)
fits <- list(
  multinomial = gam(form, family = multinomial_long(d$site, d$taxon),
                    data = d, method = "REML"),
  dirmult = gam(list(form, ~ x), family = dirmult_long(d$site, d$taxon),
                data = d, method = "REML")
)

# Sum the marginal beta-binomial mass independently of the family CDF.
bb_bounds <- function(y, size, p, phi) {
  a <- p * phi
  b <- (1 - p) * phi
  k <- 0:y
  mass <- exp(lchoose(size, k) + lbeta(a + k, b + size - k) - lbeta(a, b))
  c(sum(mass[k < y]), sum(mass))
}

render <- function(...) {
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off())
  for (plot in list(...)) print(plot)
  TRUE
}

# One column per draw, groups in order of first appearance.
check_totals <- function(counts, group, totals) {
  if (length(counts) != 4L * length(group)) return(FALSE)
  y <- matrix(as.numeric(counts), nrow = length(group))
  all(y >= 0 & y == floor(y)) &&
    all(rowsum(y, group, reorder = FALSE) == totals)
}

for (name in names(fits)) {
  fit <- fits[[name]]
  if (name == "multinomial") {
    pred <- predict_multinomial_long(fit, se.fit = TRUE)
    p <- pred$fit
    se <- pred$se.fit
    lower <- pbinom(d$count - 1, total, p)
    upper <- pbinom(d$count, total, p)
  } else {
    pred <- predict_dirmult_long(fit, se.fit = TRUE)
    p <- pred$fit[, "probability"]
    se <- pred$se.fit[, "probability"]
    bounds <- mapply(bb_bounds, d$count, total, p, pred$fit[, "concentration"])
    lower <- bounds[1, ]
    upper <- bounds[2, ]
  }
  dist <- fit$family$gratia_diagnostics(fitted(fit), fit$prior.weights, 1,
                                         fit$y, fit$linear.predictors)
  expect_numeric_equal(dist$mean, total * p, 1e-10, info = name)
  expect_numeric_equal(dist$cdf_left(d$count), lower, 1e-10, info = name)
  expect_numeric_equal(dist$cdf(d$count), upper, 1e-10, info = name)
  if (!have_diagnostics) next

  pit <- gratia::quantile_residuals(fit, type = "pit", seed = 59)
  qr <- gratia::quantile_residuals(fit, type = "quantile", seed = 59)
  expect_length(pit, nrow(d), info = name)
  expect_true(all(pit > lower & pit < upper), info = name)
  expect_numeric_equal(pnorm(qr), pit, 1e-10, info = name)
  if ("dharma_residuals" %in% getNamespaceExports("gratia")) {
    dh <- gratia::dharma_residuals(fit, n = 20L, seed = 59)
    expect_length(dh, nrow(d), info = name)
    expect_true(all(dh >= 0 & dh <= 1), info = name)
  }
  appraisal <- gratia::appraise(fit, n_simulate = 5L, n_uniform = 5L, seed = 59)
  qq <- gratia::qq_plot(fit, type = "pearson", method = "simulate",
                        n_simulate = 5L, seed = 59)
  worm <- gratia::worm_plot(fit, type = "response", method = "simulate",
                            n_simulate = 5L, seed = 59)
  expect_inherits(appraisal, "patchwork", info = name)
  expect_true(render(appraisal, qq, worm), info = name)
  if (!have_grouped) next

  if (name == "dirmult") {
    added <- gratia::add_residuals(d, fit, seed = 59)
    expect_numeric_equal(added$.residual, qr, 1e-10, info = name)
    expect_error(gratia::add_residuals(d, fit, type = "deviance"), "unavailable")
  }
  pit_rows <- gratia::add_residuals(d, fit, type = "pit", seed = 59)
  expect_numeric_equal(pit_rows$.residual, pit, 1e-10, info = name)
  types <- c("response", "pearson")
  if (name == "multinomial") types <- c(types, "deviance")
  for (type in types) {
    added <- gratia::add_residuals(d, fit, type = type)
    expect_numeric_equal(added$.residual, dist$diagnostic_residuals(d$count, type),
                         1e-10, info = paste(name, type))
  }
  prob <- gratia::fitted_values(fit)
  mu <- gratia::fitted_values(fit, quantity = "expectation")
  expect_numeric_equal(prob$.fitted, p, 1e-10, info = name)
  expect_numeric_equal(prob$.se, se, 1e-10, info = name)
  expect_numeric_equal(mu$.fitted, total * p, 1e-10, info = name)
  expect_numeric_equal(mu$.se, total * se, 1e-10, info = name)

  sizes <- total[!duplicated(d$site)]
  sims <- stats::simulate(fit, nsim = 4L, seed = 119)
  expect_true(check_totals(as.matrix(sims), d$site, sizes), info = name)
  post <- gratia::posterior_samples(fit, n_draws = 4L, seed = 119)
  expect_true(check_totals(post$.response, d$site, sizes), info = name)
  ppc <- gratia::posterior_predictive_plot(fit, n = 4L, seed = 119,
                                            scalable = FALSE)
  expect_numeric_equal(ppc$data$.response[ppc$data$.draw > 0L], post$.response,
                       1e-10, info = name)
  expect_true(render(ppc, gratia::appraise(fit, ppcheck = TRUE, n_ppc = 4L,
    n_simulate = 5L, n_uniform = 5L, seed = 119, scalable = TRUE)), info = name)

  # Reordering named coefficient columns leaves fitted and predictive
  # draws unchanged. Use distinct draws and interleaved rows.
  b <- coef(fit)
  beta <- rbind(b, b + 0.1, b / 2, b - 0.2)
  reversed <- beta[, rev(seq_along(b))]
  fitted_draws <- function(B)
    gratia::fitted_samples(fit, method = "user", draws = B)$.fitted
  response_draws <- function(B)
    gratia::posterior_samples(fit, method = "user", draws = B, seed = 91)$.response
  expect_identical(fitted_draws(reversed), fitted_draws(beta), info = name)
  expect_identical(response_draws(reversed), response_draws(beta), info = name)
  expect_true(check_totals(response_draws(beta), d$site, sizes), info = name)
  bad <- beta
  colnames(bad)[1L] <- colnames(bad)[2L]
  expect_error(fitted_draws(bad), "coefficient names")

  # Link predictions describe each native equation, including the
  # concentration shared by all category rows in a composition.
  labels <- if (name == "dirmult") c("logit", "log.concentration") else "predictor1"
  lp <- predict(fit, type = "link", se.fit = TRUE)
  link <- gratia::fitted_values(fit, scale = "link")
  expect_identical(unique(link$.parameter), labels, info = name)
  expect_numeric_equal(link$.fitted, lp$fit, 1e-10, info = name)
  expect_numeric_equal(link$.se, lp$se.fit, 1e-10, info = name)
  link_draws <- gratia::fitted_samples(fit, scale = "link", method = "user",
                                        draws = reversed)
  expect_identical(unique(link_draws$.parameter), labels, info = name)
  for (j in seq_len(nrow(beta))) {
    trial <- fit
    trial$coefficients <- beta[j, ]
    expect_numeric_equal(link_draws$.fitted[link_draws$.draw == j],
                         predict(trial, newdata = d, type = "link"), 1e-10, info = name)
  }

  # Adding a different common logit offset to every site must move the
  # native logits, but leave the probability axis and residuals unchanged.
  shifted <- d
  shift <- 2 * sin(d$site)
  shifted$off <- shifted$off + shift
  changed <- if (name == "dirmult")
    gam(list(form, ~ x), family = dirmult_long(d$site, d$taxon),
        data = shifted, method = "REML") else
    gam(form, family = multinomial_long(d$site, d$taxon),
        data = shifted, method = "REML")
  expect_numeric_equal(as.matrix(fitted(changed))[, 1L] - as.matrix(fitted(fit))[, 1L],
                       shift, 1e-7, info = name)
  panel <- function(m) gratia::residuals_linpred_plot(m, type = "response")
  grid <- function(m) gratia::scalable_residuals_linpred_plot(
    m, type = "response", density = "count", density_bins = c(8L, 7L))
  pts <- panel(fit)
  bins <- grid(fit)
  expect_identical(pts$labels$x, "Fitted category probability", info = name)
  expect_identical(bins$labels$x, pts$labels$x, info = name)
  expect_numeric_equal(pts$data$eta, p, 1e-10, info = name)
  expect_numeric_equal(pts$data$residuals, d$count - total * p, 1e-10, info = name)
  expect_length(residuals(fit, type = "deviance"), n, info = name)
  expect_numeric_equal(as.matrix(panel(changed)$data), as.matrix(pts$data), 1e-7,
                       info = name)
  expect_numeric_equal(as.matrix(grid(changed)$data), as.matrix(bins$data), 1e-7,
                       info = name)

  # New data need no counts. A zero total must give zero draws and expectations.
  i <- rev(which(d$site %in% c(2, 5, 8)))
  nd <- d[i, c("site", "taxon", "off", "x")]
  native <- predict(fit, newdata = nd, type = "link", se.fit = TRUE)
  new_link <- gratia::fitted_values(fit, data = nd, scale = "link")
  expect_identical(unique(new_link$.parameter), labels, info = name)
  expect_numeric_equal(new_link$.fitted, native$fit, 1e-10, info = name)
  expect_numeric_equal(new_link$.se, native$se.fit, 1e-10, info = name)
  sizes <- c(21, 0, 9)
  g <- nd$site
  k <- nd$taxon
  m <- sizes[match(g, unique(g))]
  prob <- gratia::fitted_values(fit, data = nd, group = g, category = k)
  mu <- gratia::fitted_values(fit, data = nd, group = g, category = k,
                              totals = sizes, quantity = "expectation")
  expect_numeric_equal(prob$.fitted, p[i], 1e-10, info = name)
  expect_numeric_equal(mu$.fitted, m * p[i], 1e-10, info = name)
  expect_numeric_equal(mu$.se, m * se[i], 1e-10, info = name)
  draws <- gratia::fitted_samples(fit, data = nd, group = g, category = k,
    totals = sizes, quantity = "expectation", method = "user",
    draws = rbind(coef(fit), coef(fit)))
  expect_numeric_equal(draws$.fitted, rep(m * p[i], 2L), 1e-10, info = name)
  sims <- stats::simulate(fit, nsim = 4L, seed = 59, data = nd,
                          group = g, category = k, totals = sizes)
  post <- gratia::posterior_samples(fit, data = nd, group = g, category = k,
                                    totals = sizes, n_draws = 4L, seed = 59)
  pred <- gratia::predicted_samples(fit, data = nd, group = g, category = k,
                                    totals = sizes, n_draws = 4L, seed = 59)
  expect_numeric_equal(pred$.response, as.matrix(sims), 1e-10, info = name)
  expect_true(check_totals(as.matrix(sims), g, sizes), info = name)
  expect_true(check_totals(post$.response, g, sizes), info = name)
  expect_error(gratia::fitted_values(fit, data = nd, group = g, category = k,
                                     quantity = "expectation"), "totals")
  expect_error(gratia::fitted_values(fit, data = nd[-1, ], group = g[-1],
                                     category = k[-1]), "one row per category")
}

if (have_grouped) {
  # Exercise real family likelihoods, including offsets, with and without
  # smooths. The default must not call gam.mh() for the parametric fit.
  d$a <- c(0, 1, -0.5)[as.integer(d$taxon)]
  smooth <- count ~ taxon + s(x, by = a, k = 5, bs = "cr", pc = 0) + offset(off)
  ml <- gam(smooth, family = multinomial_long(d$site, d$taxon),
            data = d, method = "REML")
  dm <- gam(list(smooth, ~ 1), family = dirmult_long(d$site, d$taxon),
            data = d, method = "REML")
  mh <- function(fit, ...)
    gratia::post_draws(fit, method = "mh", n_draws = 4L, burnin = 2L,
                       seed = 43, ...)
  for (fit in list(fits$multinomial, ml)) {
    target <- getFromNamespace("sampling_family_target", "gratia")(fit)
    expect_numeric_equal(target$log_likelihood(coef(fit)), logLik(fit), 1e-10)
    default <- mh(fit)
    family_draws <- mh(fit, mh_backend = "family")
    expect_true(all(is.finite(default)) && all(is.finite(family_draws)))
    if (!length(fit$smooth)) {
      expect_identical(default, family_draws)
      expect_error(mh(fit, mh_backend = "mgcv"), "without smooths")
    } else {
      expect_identical(default, mh(fit, mh_backend = "mgcv"))
    }
  }
  for (fit in list(fits$dirmult, dm)) {
    for (backend in c("mgcv", "family", "gratia"))
      expect_error(mh(fit, mh_backend = backend), "improper posterior")
    expect_error(gratia::posterior_samples(fit, method = "mh", n_draws = 4L),
                 "improper posterior")
  }

  # A near-multinomial fit can produce Gaussian draws that overflow exp().
  # This is a simulation check only. The Gaussian approximation is unreliable.
  set.seed(4)
  n <- 60L
  y <- t(rmultinom(n, 30L, c(0.3, 0.2, 0.5)))
  g <- data.frame(id = rep(seq_len(n), 3L),
                  taxon = factor(rep(letters[1:3], each = n)), y = c(y))
  edge <- suppressWarnings(gam(list(y ~ taxon, ~ 1), data = g, method = "REML",
                              family = dirmult_long(g$id, g$taxon)))
  counts <- gratia::posterior_samples(edge, n_draws = 100L, seed = 3)$.response
  expect_true(all(rowsum(matrix(counts, nrow(g)), g$id) == 30L))
  extreme <- rbind(coef(edge), coef(edge))
  extreme[, 3L] <- c(740, -1000)
  for (stream in c(FALSE, TRUE)) {
    ppc <- gratia::posterior_predictive_plot(edge, n = 2L, method = "user",
      draws = extreme, seed = 19, scalable = stream)
    expect_true(render(ppc))
  }
}

# Both covariance choices should reach grouped predictions and coefficient
# draws unchanged. Use a smooth signal and unequal group totals so either
# dropping the correction or treating counts as probabilities is detectable.
if (have_grouped) {
  source(system.file("tinytest", "helpers-dirmult-smoothing.R", package = "inlaws",
                     mustWork = TRUE), local = TRUE)
  d <- d[1:73, ]
  rows <- data.frame(id = seq_len(nrow(d)), taxon = factor(rep(letters[1:3], each = nrow(d))),
                     count = c(d$y), x = d$x, z = d$z, w = d$w, o = d$o)
  rows$b <- as.numeric(rows$taxon == "b")
  rows$off <- rows$o * (rows$b - (rows$taxon == "c")) + rows$z
  rows <- rows[sample.int(nrow(rows)), ]
  first <- count ~ taxon + s(x, by = b, k = 5, bs = "cr", pc = 0.5) + offset(off)
  total <- ave(rows$count, rows$id, FUN = sum)
  for (two in c(FALSE, TRUE)) {
    f <- if (two) list(first, ~ z + offset(o / 2)) else first
    fam <- if (two) dirmult_long else multinomial_long
    predict_long <- if (two) predict_dirmult_long else predict_multinomial_long
    for (scale in c("coefficient", "probability")) {
      nei <- long_nei(rows$id, rows$taxon, jackknife = TRUE, jackknife_scale = scale)
      fit <- gam(f, family = fam(rows$id, rows$taxon), weights = w, data = rows,
                 method = "NCV", nei = nei)
      expect_true(max(abs(fit$Vp - fit$Vc)) > 1e-7)
      for (uc in c(FALSE, TRUE)) {
        ref <- predict_long(fit, se.fit = TRUE, unconditional = uc)
        p <- as.matrix(ref$fit)[, 1L]
        se <- as.matrix(ref$se.fit)[, 1L]
        prob <- gratia::fitted_values(fit, unconditional = uc)
        counts <- gratia::fitted_values(fit, unconditional = uc, quantity = "expectation")
        expect_numeric_equal(prob$.fitted, p, 1e-10)
        expect_numeric_equal(prob$.se, se, 1e-10)
        expect_numeric_equal(counts$.se, total * se, 1e-10)

        set.seed(71)
        beta <- mgcv::rmvn(4, coef(fit), vcov(fit, unconditional = uc))
        X <- model.matrix(fit)
        k <- if (two) attr(X, "lpi")[[1L]] else seq_along(coef(fit))
        eta <- X[, k, drop = FALSE] %*% t(beta[, k, drop = FALSE]) + rows$off
        expected <- apply(exp(eta), 2L, function(v) v / ave(v, rows$id, FUN = sum))
        draws <- gratia::fitted_samples(fit, n_draws = 4, seed = 71,
                                        mvn_method = "mgcv", unconditional = uc)
        expect_numeric_equal(draws$.fitted, expected, 1e-9)
      }
    }
  }
}
