# These families have no componentwise deviance residuals for appraise().
# Exercise the default explicitly, including the distinction between the
# dirmult row deviance and the marginal residuals used by gratia.
set.seed(419)
n <- 180L
x <- runif(n, -1, 1)
p <- rbeta(n, 3 + x, 4 - x)
counts <- rbinom(n, 12, p)
responses <- list(
  bgevlss = bgevlss()$rd(cbind(x, 1, 0.25)),
  egpdlss = egpdlss()$rd(cbind(exp(x), 0.15, 1.4)),
  dirichlet = cbind(a = p, b = 1 - p),
  logistic_normal = cbind(a = p, b = 1 - p),
  dirmult = cbind(a = counts, b = 12 - counts),
  multinomial_logistic_normal = cbind(a = counts, b = 12 - counts),
  `zoibetals (both)` = zoibetals()$rd(cbind(x, 2, -1, -1))
)
have_appraise <- requireNamespace("gratia", quietly = TRUE) &&
  utils::packageVersion("gratia") >= "0.12.1"
for (family in list(bgevlss(), egpdlss(), dirichlet(), logistic_normal(2),
                    dirmult(), multinomial_logistic_normal(), zoibetals())) {
  label <- family$family
  dat <- data.frame(x = x)
  dat$y <- responses[[label]]
  formulas <- c(list(y ~ x), rep(list(~ 1), family$nlp - 1L))
  fit <- gam(formulas, family = family, data = dat, method = "REML")
  expect_identical(attr(fit, "gratia.default_residual_type"), "quantile", info = label)
  if (have_appraise) {
    plots <- gratia::appraise(fit, n_simulate = 4L, n_uniform = 4L, seed = 12)
    expect_inherits(plots, "patchwork", info = label)
  }
}
