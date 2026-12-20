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

  # New data need no counts. A zero total must give zero draws and expectations.
  i <- rev(which(d$site %in% c(2, 5, 8)))
  nd <- d[i, c("site", "taxon", "off", "x")]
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
