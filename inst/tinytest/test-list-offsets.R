# Offset arguments must be rejected during setup, including when a formula
# already specifies an offset. Check each constructor before response-specific
# preprocessing, so these checks need no likelihood evaluations.
d <- data.frame(y = 1:12, x = seq_len(12) / 12, a = seq(-0.2, 0.2, length.out = 12))
d$zero <- 0
message_part <- "Specify offsets using offset() in the appropriate formula."
families <- list(
  adjacent_category(3), beta_nb(), betabinomial(), betals(), bgevlss(),
  cgammals(), cgen_gammalss(), clognormalls(), cmpls(), continuation_ratio(3),
  dirichlet(), dirmult(), egpdlss(), extended_beta(), gen_gammalss(), gpdlss(),
  hurdle_cumulative(4), hurdle_gamma(), hurdle_lognormal(), hyper_poissonls(),
  log_logisticls(), logistic_normal(), multinomial(2), mvt(), nbls(), pigls(),
  scatlss(), stopping_ratio(3), von_mises(), weibulls(), zanb(),
  zibeta_binomial(), zinb(), zipoisson(), zoibetals(),
  # One-element lists follow the same setup path as larger lists.
  adjacent_category(2), continuation_ratio(2), stopping_ratio(2), multinomial(1)
)
for (fam in families) {
  # hurdle_cumulative() supplies the gap formulas itself.
  nr <- if (fam$family == "hurdle_cumulative") 2L else fam$nlp
  formulas <- c(list(y ~ x + offset(a)), rep(list(~ 1), nr - 1L))
  label <- paste(fam$family, nr)
  expect_error(
    gam(formulas, family = fam, data = d, offset = zero, fit = FALSE),
    message_part, fixed = TRUE, info = label
  )
  setup <- gam(formulas, family = fam, data = d, offset = NULL, fit = FALSE)
  expect_equal(setup$offset[[1L]], d$a, info = label)

  # A bare formula still uses mgcv's usual additive offset handling.
  if (nr == 1L) {
    single <- gam(formulas[[1L]], family = fam, data = d, offset = x, fit = FALSE)
    expect_equal(single$offset, d$a + d$x, info = label)
  }
}

# A separate nonconstant offset used to disappear silently during fitting.
expect_error(
  gam(list(y ~ x, ~ 1), family = nbls(), data = d, offset = a, method = "REML"),
  message_part, fixed = TRUE
)

# A literal column name can coincide with model.frame()'s offset label.
d[["(offset)"]] <- d$x
named <- list(y ~ `(offset)`, ~ 1)
expect_inherits(gam(named, family = nbls(), data = d, fit = FALSE), "gam.prefit")
expect_error(
  gam(named, family = nbls(), data = d, offset = a, fit = FALSE),
  message_part, fixed = TRUE
)

# A wrapper can explicitly pass NULL. Each formula offset must survive setup
# and stay with the correct predictor when the setup is reused.
set.seed(42)
d <- data.frame(x = runif(150), a = runif(150, -0.5, 0.5), b = runif(150, -0.2, 0.2))
d$y <- rnbinom(nrow(d), mu = exp(1 + d$x + d$a), size = 3 * exp(d$b))
setup_model <- function(off = NULL) {
  gam(list(y ~ x + offset(a), ~ offset(b)), family = nbls(), data = d,
      offset = off, fit = FALSE)
}
expect_error(setup_model(d$a), message_part, fixed = TRUE)
G <- setup_model()
fit <- gam(G = G, method = "REML")
expect_equal(fit$offset, list(d$a, d$b))
nd <- transform(d, a = 0, b = 0)
expect_equal(
  unname(predict(fit, newdata = d) - predict(fit, newdata = nd)),
  unname(cbind(d$a, d$b)), tolerance = 1e-10
)

if ("scasm" %in% getNamespaceExports("mgcv")) {
  formulas <- list(y ~ s(x, bs = "sc", xt = "m+", k = 5) + offset(a), ~ offset(b))
  expect_error(
    mgcv::scasm(formulas, family = nbls(), data = d, offset = a, fit = FALSE),
    message_part, fixed = TRUE
  )
  G <- mgcv::scasm(formulas, family = nbls(), data = d, offset = NULL, fit = FALSE)
  expect_equal(G$offset, list(d$a, d$b))
}
