source("helpers.R", local = TRUE)

# Recreate one likelihood with the response laid out in two ways. Keep
# trial totals and case weights separate from the number of sampling units.
set.seed(4)
n <- 60L
wide_data <- data.frame(id = seq_len(n))
wide_data$y <- t(rmultinom(n, 30, c(0.3, 0.2, 0.5)))
overdispersed <- t(vapply(seq_len(n), function(i)
  drop(rmultinom(1L, 30L, rgamma(3L, c(1, 2, 3)))), integer(3L)))
taxa <- factor(rep(letters[1:3], each = n))
for (dm in c(FALSE, TRUE)) {
  if (dm) wide_data$y <- overdispersed
  for (excluded in c(FALSE, TRUE)) {
    wide_data$w <- if (excluded) rep(c(0, 0.5, 2), length.out = n) else 1
    d <- data.frame(id = wide_data$id, taxon = taxa, y = c(wide_data$y), w = wide_data$w)
    d <- d[sample.int(nrow(d)), ]
    if (dm) {
      wide <- gam(list(y ~ 1, ~ 1, ~ 1), family = dirmult(2), data = wide_data,
                  weights = w, method = "REML")
      long <- gam(list(y ~ taxon, ~ 1), family = dirmult_long(d$id, d$taxon),
                  data = d, weights = w, method = "REML")
    } else {
      wide <- gam(list(y ~ 1, ~ 1), family = multinomial(2), data = wide_data,
                  weights = w, method = "REML")
      long <- gam(y ~ taxon, family = multinomial_long(d$id, d$taxon),
                  data = d, weights = w, method = "REML")
    }
    active <- if (excluded) 40L else 60L
    k <- if (dm) 3 else 2
    for (m in list(long, wide)) {
      expect_identical(n_compositions(m), active)
      expect_identical(n_compositions(m, include_zero_weight = TRUE), n)
      expect_numeric_equal(composition_bic(m), -2 * as.numeric(logLik(m)) +
                           k * log(active), 1e-8)
    }
    # Ordinary reporting still uses mgcv's design rows. AIC and the
    # likelihood have always agreed, unlike the default BIC penalty.
    expect_equal(nobs(long), 3 * nobs(wide))
    expect_equal(length(residuals(long)), n)
    expect_equal(nrow(model.matrix(long)), 3L * n)
    expect_numeric_equal(df.residual(long) - df.residual(wide), 2 * n, 1e-9)
    expect_numeric_equal(logLik(long), logLik(wide), 1e-8)
    expect_numeric_equal(AIC(long), AIC(wide), 1e-8)
    expect_numeric_equal(BIC(long) - BIC(wide), k * log(3), 1e-7)
    tab <- composition_bic(wide, long)
    expect_identical(rownames(tab), c("wide", "long"))
    expect_numeric_equal(tab$n, rep(active, 2), 0)
    expect_numeric_equal(tab$df, rep(k, 2), 1e-10)
    expect_numeric_equal(tab$BIC, rep(BIC(wide), 2), 1e-8)
    if (!excluded) all_groups <- long else
      expect_warning(composition_bic(all_groups, long), "different numbers")
  }
}
expect_error(n_compositions(long, include_zero_weight = 1), "TRUE or FALSE")
expect_error(composition_bic(lm(w ~ id, data = wide_data)), "multinomial")
