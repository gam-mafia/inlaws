# Exercise shared setup checks before response-specific preprocessing.
families <- list(
  adjacent_category(3), beta_nb(), beta_binomial(), betals(), bgevlss(),
  cgammals(), cgen_gammalss(), clognormalls(), cmpls(), continuation_ratio(3),
  dirichlet(), dirmult(), dirmult_long(rep(1:4, each = 3), rep(1:3, 4)),
  egpdlss(), extended_beta(), gen_gammalss(), gpdlss(),
  hurdle_cumulative(4), hurdle_gamma(), hurdle_lognormal(), hyper_poissonls(),
  log_logisticls(), logistic_normal(), multinomial(2),
  multinomial_logistic_normal(2),
  multinomial_long(rep(1:4, each = 3), rep(1:3, 4)), mvt(), nbls(), pigls(),
  scatlss(), stopping_ratio(3), von_mises(), weibulls(), zanb(),
  zibeta_binomial(), zinb(), zipoisson(), zoibetals(),
  # One-element lists follow the same setup path as larger lists.
  adjacent_category(2), continuation_ratio(2), stopping_ratio(2), multinomial(1),
  multinomial_logistic_normal(1, sigma = 0.3)
)
