# inlaws 0.0.0.9001

## New features

* Added `multinomial_logistic_normal()` for grouped counts with varying
  totals and zero counts. The model separates multinomial sampling from
  variation in the underlying composition. Use a common logit standard
  deviation, estimate separate values by category or group, or supply
  fixed values. `multinomial_logistic_normal_pool()` partially pools log
  standard deviations. Set `rank` to fit up to five residual factors
  jointly with the smooths. Helpers return loadings, scores and residual
  covariances on log-ratio contrasts.

  The family supports REML, NCV and QNCV in `mgcv::gam()`. Response
  predictions average proportions over new Gaussian deviations.
  `multinomial_logistic_normal_log_mass()` scores whole count vectors.
  The family also supports joint simulation and gratia diagnostics.

  For three to five factors, `sparse_level` selects a nested sparse grid.
  Use `ncv_block_size` and `ncv_cache` to manage derivative storage.
  On OpenMP builds, `nthreads` and `ncv.threads` in `mgcv::gam.control()`
  control parallel fitting and neighbourhood cross-validation.

* Added `grouped_response_draws()` for predictive simulation from
  beta-binomial, zero-inflated beta-binomial, multinomial, multinomial
  logistic-normal and Dirichlet-multinomial models at supplied coefficient
  draws. New data require their own group totals, independent of the case
  weights.

  For long-format counts, supply group and category identifiers and one
  total per group in order of first appearance. Dirichlet-multinomial
  draws use the limiting distributions when exponentiating a finite log
  concentration would overflow or underflow.

* Added `continuation_ratio()` and `stopping_ratio()` for sequential ordinal
  models with an additive location predictor and optional log-discrimination
  predictor. Both support REML, NCV and QNCV in `gam()`, category probability
  predictions, simulation and native gratia diagnostics.

* Added `hurdle_cumulative()` for ordered grades with a distinct lowest
  category. It fits separate additive predictors for the probability of
  grade zero and the severity of positive grades with REML, NCV and QNCV in
  `gam()`. It supplies full category probabilities, simulation and native
  gratia diagnostics for discrete responses.

* Added `adjacent_category()` for ordered responses in `gam()`, with REML, NCV
  and QNCV smoothing selection and gratia diagnostics.

* Added `extended_beta()` for responses on a continuous scale from zero to one,
  including exact zeros and ones. Separate formulae model the mean and precision
  of an underlying beta distribution and how far it extends past each end of
  the response range. Supports REML, NCV and QNCV in `gam()`, response predictions,
  simulation and randomised quantile residuals with gratia. The endpoint
  calculation retains small differences between log probabilities at high
  precision near the censored-normal limit.

* Added `von_mises()` for directions, times of day and other circular data in
  `gam()`. It models the mean direction and how closely observations cluster
  around it. Use `period` to fit angles in degrees or times in decimal hours.
  Supports tan-half and identity links for direction, REML, NCV and QNCV,
  and gratia diagnostics with simulation and probability functions for angles.

* Added `multinomial()` to model counts by category, with one formula for each
  category after the first. An optional `loadings` matrix lets additional
  predictors contribute to several category log odds with different fixed
  weights. `gam()` supports REML, NCV and QNCV.
  `gratia::appraise()` simulates counts at the observed totals for each group.

* Added `n_compositions()` and `composition_bic()` to compare multinomial
  and Dirichlet-multinomial fits using independent compositions as the
  sampling units in both wide and long layouts.

* Added `multinomial_long()` for grouped counts in a single formula with one
  row per category. Fit by REML, NCV or QNCV. Both cross-validation criteria
  leave out complete groups. Use `long_nei()` to expand custom
  neighbourhoods or request whole-group jackknife covariance. Use
  `predict_multinomial_long()` for probabilities and standard errors in
  the original row order. Diagnostic plots use signed marginal residuals
  and joint simulations at the observed totals. The family checks that
  category contrasts and penalties together identify the model. Both
  long families warn about unpenalised logit separation and record the
  result in `fit$long.separated`. They sum scores across neighbourhoods
  and account for repeated predictions of the same group when calculating
  smoothing uncertainty.
  Use `long_jackknife_covariance()` to inspect the deletion covariance
  before the correction for smoothing bias, which depends on the units
  and coding of the coefficients. The experimental
  `jackknife_scale = "probability"` option in `long_nei()` estimates the
  multiplier using fitted category probabilities for both long families.
  With `se.fit = TRUE`, `predict_multinomial_long()` and
  `predict_dirmult_long()` now accept `unconditional = TRUE` to include
  smoothing parameter uncertainty when available.

* Added `dirmult_long()` for overdispersed counts with one row per category.
  A second formula models the log concentration shared by a group.
  Fitting and prediction allow for round-off when checking that
  concentration predictors and offsets are constant within each group.
  `predict_dirmult_long()` returns probabilities and concentrations with
  optional standard errors. As with `multinomial_long()`, NCV, QNCV and
  jackknife covariance operate on complete groups. The family checks
  concentration effects using informative groups, warns near both
  concentration boundaries and flags the improper posterior from a
  flat prior on the log concentration intercept for gratia. If a
  predicted concentration exceeds the numerical range, use the log
  concentration and its standard error on the link scale.

* Added `zipoisson()` for zero-inflated Poisson counts with separate additive
  predictors for the Poisson mean and the structural-zero probability. It
  supports REML, NCV and QNCV in `gam()` and provides complete response
  distribution callbacks and native gratia diagnostics.

* Added `mvt()` to fit several continuous responses together with a
  Student-t distribution. Each response column has its own centre and scale
  predictors, and the columns share one degrees-of-freedom predictor. The
  family estimates a residual correlation matrix and supports REML, NCV and
  QNCV in `gam()`, joint simulation and gratia diagnostics for each response
  column.

* Added `beta_nb()` for counts that can take very large values. It models
  the expected count, size and tail shape on the log scale in `gam()`, using
  Stan's beta-negative binomial distribution. It supports REML, NCV and QNCV
  for choosing smoothness, with analytic likelihood derivatives through
  fourth order. Includes model checks in gratia and functions for simulation,
  probabilities and quantiles.

* Added `dirichlet_multinomial()` as an alias for `dirmult()`.

* Added `hurdle_gamma()` and `hurdle_lognormal()` for responses with a
  point mass at zero and a positive continuous component. Both model
  the positive-part arithmetic mean, dispersion, and zero probability
  with separate predictors. Both support REML with Newton and BFGS and
  NCV/QNCV with BFGS in `gam()`. They supply predictions for the complete
  response mean, distribution callbacks, and native gratia diagnostics.

* Added `zibeta_binomial()` for counts of successes in groups of trials. It
  models the chance of success, how much that chance varies between similar
  groups, and the chance that a group can only produce zeros. Fits support
  REML, NCV and QNCV in `gam()` and model checks in gratia.

* Added `logistic_normal()` for positive compositions with separate
  additive log-ratio mean and scale predictors and a full residual correlation
  matrix. Supports REML, NCV and QNCV in `gam()`, compositional center
  predictions, joint simulation, marginal response diagnostics in gratia,
  and optional LKJ-style correlation shrinkage. Intended for modest numbers
  of parts.

* Added `bgevlss()` for blended GEV responses with separate location
  quantile, log-spread and log-shape predictors. Includes analytic
  fourth-order derivatives, REML Newton/BFGS/EFS and NCV/QNCV BFGS in
  `gam()`, shape-constrained REML/EFS in `scasm()`, distribution callbacks
  and native gratia diagnostics.
  Constrained fits report AIC and log likelihood at the returned coefficients.

* Added `egpdlss()` for extended generalized Pareto model 1 with separate
  scale, tail shape, and bulk shape predictors. Includes distribution and
  gratia diagnostic callbacks, REML with Newton, BFGS and EFS in `gam()`,
  NCV/QNCV with BFGS, and REML with EFS for constrained fits in `scasm()`.

* Added `weibulls()` for separate Weibull arithmetic-mean and shape
  predictors in `gam()` (REML, NCV and QNCV) and `scasm()` (REML/EFS),
  and `weibull()` for a mean predictor with estimated or fixed global shape
  in `gam()` and ordinary or discrete `bam()`. Both use the exact positive
  response likelihood, analytic fourth-order derivatives, and native
  response-distribution and gratia diagnostic callbacks.

* Added `hyper_poissonls()` with exact log-mean and log-dispersion predictors
  for hyper-Poisson counts, shared terms and offsets, REML Newton/BFGS/EFS,
  NCV/QNCV BFGS, distribution callbacks with stable log tails and CDF-step
  quantiles, and native gratia diagnostics.

* Added `scatlss()` for Student-t location, scale and degrees-of-freedom
  predictors, stable density and deviance evaluation, analytic fourth-order
  derivatives, REML Newton/BFGS and NCV/QNCV BFGS in `gam()`, distribution
  callbacks and native diagnostics.
  NCV/QNCV are tested on mgcv 1.9-4 with signed-Hessian deletion solves
  and local score/jackknife compatibility measures; the extended-family
  response-subsetting restriction does not apply to this numeric response.
  Uses the shared structure guard for missing-row neighbourhood preprocessing,
  retaining valid whole-group omissions.

* Added `betals()` for beta responses with separate logit-mean and
  log-precision smooth predictors, simulation, CDF, quantile, and diagnostic
  callbacks. In `gam()`, REML with Newton or BFGS allows an intercept-only
  formula for either predictor. Grouped NCV and QNCV handle offsets and
  non-unit `gamma` even with a single smoothing parameter.

- Add `log_logistic()` and `log_logisticls()` for arithmetic mean and
  log-response logistic scale, using log/logit links. Includes distribution
  callbacks, analytic fourth-order derivatives, and REML, NCV and QNCV in `gam()`.
  The single-predictor family also supports ML and discrete `bam()`.

* Added `cmpls()` with separate log-mean and log-dispersion predictors for
  Conway-Maxwell-Poisson counts, REML, NCV, and QNCV support in `gam()`, and
  simulation, CDF, and quantile callbacks.

* Added `pigls()` for Poisson inverse Gaussian counts with separate log-mean
  and log-dispersion predictors, REML, NCV, and QNCV fitting in `gam()`, and
  simulation, CDF, and quantile callbacks.

* Added `pig()` for Poisson inverse Gaussian count models with fixed or
  estimated global dispersion, REML/ML/NCV/QNCV support, ordinary and discrete
  `bam()` fitting, and simulation, CDF, and quantile callbacks.

* Added `cgammals()` for censored gamma models with separate log-mean and
  log-dispersion predictors, REML, NCV, and QNCV fitting, and distribution callbacks.

* Migrated 14 additional mgcv family constructors, their distribution callbacks,
  mathematical notes, and regression tests from mgcvUtils development branches.
  Extended-family fitting for `cgamma()`, `clognormal()`, `cmp()` and
  `gpoisson()` now has regression coverage for GAM REML/ML, ordinary
  BAM REML/ML/fREML and discrete BAM fREML/NCV, with fixed or estimated
  dispersion, offsets and case weights.
  Native response predictions for `zinb()` and `zanb()` include the complete
  response mean, variance, and zero probability after the original three
  component parameters, with full-covariance delta-method standard errors.
  Hurdle negative-binomial diagnostics and Pearson residuals preserve the
  positive-count variance even when the conditional mean rounds to one.
  NCV and QNCV are available for `dirichlet()`, `gpdlss()`, `nbls()`,
  and `ordbeta()`, and QNCV is available for `beta_binomial()` and
  `clognormalls()`. `ordbeta()` supports ordinary and discrete `bam()`.
  The `predict_ordbeta()` helper exposes the response components.
  `dirmult()` has stable analytic derivatives through fourth order for REML
  Newton and BFGS, and NCV/QNCV with BFGS.

* Accept `scaled.pearson` residuals for `nbls()`, `zinb()`, and `zanb()`.
  The `cumulative_link()` CDF accepts the `logp` argument used by other families.

* All family constructors now supply native `gratia_diagnostics()` factories
  without requiring gratia. They bind fitted parameters to response moments,
  count left limits, ordinal and ordered-beta masses, censoring intervals, and
  beta-binomial count functions. Beta-binomial quantiles retain extreme log
  probabilities. Tail sums use bounded memory and report an error above one
  million terms, including for `dirmult()` margins.
  Multivariate families provide component moments and marginal CDFs with
  joint simulation. `dirmult()` simulations preserve group totals above
  the 32-bit integer limit. For `dirichlet()` and
  `logistic_normal()`, `gratia::posterior_samples()` uses the full set of
  distribution parameters from each coefficient draw. Fitted Dirichlet
  generators retain the response column names. Heavy-tail families
  report undefined moments explicitly. For `betals()` and `beta_binomial()`,
  simulated QQ and worm plots recompute deviance residuals for each draw.
  These families and `zibeta_binomial()` reuse fitted row deviances only
  while their inputs are unchanged. For `von_mises()` and `zibeta_binomial()`,
  `gratia::log_lik()` includes case weights in each observation's contribution.
  Single-predictor Weibull, log-logistic and censored families use the fitted
  global nuisance parameter even when predictions have one matrix column.
  For `cgamma()` and `clognormal()`, pointwise likelihoods retain the
  censoring bounds and case weights.
* Censored constructors accept a known `observe` function for simulated
  diagnostic references. `censoring_process()` implements shared scalar limits;
  interval PIT and quantile checks remain available when the rule is unknown.

* Added `cgen_gammalss()` for censored generalized gamma mean, scale and
  transformed-shape models, with exact, left-, right- and interval-censored
  responses, REML and NCV/QNCV in `gam()`, distribution callbacks, and native
  gratia diagnostics.

* Added `zoibetals()` with configurable zero, one, or both endpoint
  masses, separate interior mean, precision and membership predictors, EFS
  REML fitting, named component/moment predictions, distribution callbacks,
  and native randomized quantile diagnostics.

* Added `gen_gammalss()` for generalized gamma mean, scale and transformed
  shape models. Log links model the arithmetic mean, Prentice scale, and
  `r = 1 + sigma * Q`, ensuring a finite mean. Includes REML, NCV and QNCV
  in `gam()`, distribution callbacks, and native gratia diagnostics.
  Constant scale and shape predictors are supported with both REML optimizers.

## User visible changes

* Renamed `betabinomial()` to `beta_binomial()` to match `zibeta_binomial()`.
  `betabinomial()` remains an exported alias. Both names keep the family
  identifier `"betabinomial"`.

* `gratia::appraise()` now defaults to quantile residuals for `bgevlss()`,
  `egpdlss()`, `dirichlet()`, `dirmult()`, `logistic_normal()` and `zoibetals()`.
  Native `residuals()` defaults are unchanged.

* With a list of formulas, inlaws now rejects a non-`NULL` `offset` argument
  to `gam()` or `scasm()`, even for a list of one formula. Put `offset()` in
  the formula for the intended predictor. Previously, the argument could
  be silently ignored. `adjacent_category()` applied it to location during
  fitting.

* `gpdlss()` is the canonical name for the generalized Pareto family.
  `gpd()` remains an exported alias. Previously fitted models retain
  their family identifier and callbacks.

* `ordbeta()` response predictions now return a five-column matrix ordered
  `mu`, `p0`, `pI`, `p1`, `mean`, following `zoibetals()` conventions. These
  contain the conditional interior mean, zero/interior/one probabilities, and
  complete response mean. Code expecting the previous mean vector should use
  column 5 or `predict_ordbeta(fit)`. The helper selects standard predictions
  and restores column names, with probabilities now named `p0`, `pI`, `p1`.
  Delta-method standard errors condition on fitted precision and active
  cutpoints, including with `unconditional = TRUE`. Link predictions and
  the interior means stored in `fitted.values` retain their representation.

* Renamed `gp()` to `gpoisson()` to distinguish it from `gpd()`. Update
  existing calls to the new name; the old constructor is no longer exported.

* Renamed `ocat_link()` to `cumulative_link()`. Update existing calls to the
  new name; the old constructor is no longer exported.

* Replaced the statmod dependency with internally generated and cached
  Gauss-Legendre quadrature rules for the censored gamma and log-normal families.

* Interpret `clognormal(theta = 0)` as estimation from the default start,
  matching the other scalar-dispersion constructors.

## Bug fixes

* In extended families, `gam()` now explains how to avoid an mgcv BFGS
  dimension error when estimating family parameters with exactly one
  penalty and its smoothing parameter fixed. Use REML or ML with the
  default Newton optimizer and omit `nei`. NCV and QNCV require BFGS.

* Guard against a silent change of jackknife covariance when NCV or QNCV
  deletion or prediction indices carry names. Use `unname()` on `nei$a`
  and `nei$d` or explicitly disable the jackknife.

* Stop before the mgcv ML penalty calculation can terminate R when
  `gam()` fits `gpoisson()`, `weibull()` or `cumulative_link(link = "cauchit")`
  with zero case weights. Omit zero-weight rows before using ML or use REML.

* Preserve empty threshold derivative matrices for binary
  `cumulative_link()` models with zero case weights. These fits could fail
  even with REML.

* With identity and square-root links, `nbls()` now returns `NA` for the
  predicted mean and its standard error outside the positive predictor
  domain. Size and link predictions remain available.

* Preserve positive deviance contributions when the observed count equals
  the fitted mean in `zinb()`, `zanb()` and `pigls()`. This prevents spurious
  explained deviance in intercept-only mixture models.

* Retain the deviance contribution of a tied category midpoint in
  `cumulative_link()` residuals. Reject negative, nonfinite or all-zero
  case weights in both `gam()` and `bam()`.

* Keep the saturated mean calculation for `zanb()` on the log scale so
  large positive counts can no longer break deviance calculation when the
  probability of a positive count rounds to one.

* In `gam()`, reject partly fixed or linked smoothing parameters before
  extended Fellner–Schall (EFS) optimisation starts. This avoids an internal
  mgcv error in families including `nbls()`, `zinb()` and `zanb()`. EFS
  still accepts all-free, unlinked parameters and entirely fixed models.

* With `na.action = na.exclude`, `cgammals()`, `clognormalls()`, `gpdlss()`,
  `log_logisticls()`, `nbls()`, `zinb()` and `zanb()` now calculate deviance
  from the rows used to fit the model. Residuals still contain `NA` at
  excluded positions.

* Guard against incorrect NCV and QNCV jackknife covariance when mgcv
  would count offsets twice or pair predictions with the wrong responses.
  Stop before optimisation if the calculation requires deviance residuals
  that the family does not define.
  Setting `nei$jackknife <- FALSE` retains the neighbourhood criterion
  without the jackknife adjustment. Use the held-out fitted values
  consistently when computing the residuals for that adjustment.

* Isolate estimated nuisance state across direct fits, including for the
  censored, ordinal, and count families. Report likelihood and deviance
  at the final parameters in discrete BAM.

* Reject nonunit likelihood scales in `gam()` for fixed-scale extended
  families and in `gam()` and `scasm()` for general families, including
  when reusing a setup. Previously a fitted model could report a scale
  inconsistent with the likelihood and coefficient covariance.

* Stabilize generalized Poisson BAM working information and preserve the
  NCV settings when initializing its family.

* Reject GAM NCV and QNCV for `cgamma()`, `clognormal()`, `cmp()` and
  `gpoisson()` under mgcv 1.9-4 for independent upstream numerical NCV bugs.
  The censored families also lose response censoring information during
  held-out evaluation. For `gpoisson()` with estimated dispersion or fixed
  dispersion above one, require mgcv 1.9-6 or later and one deletion per
  neighbourhood to prevent incorrect Cholesky updates. This includes
  supplementary scores requested with `nei`. Discrete BAM NCV remains
  available subject to the shared neighbourhood qualification below.

* Reject out-of-range indices and inconsistent group boundaries in explicit
  NCV neighbourhoods on complete data and after missing-row omission in
  all NCV-capable general families, including QNCV and `nei` during REML.
  Check for trailing ungrouped indices even when reusing a `gam()` setup.
  Correctly adjusted whole-group omissions and default leave-one-out after
  omission remain available. Document the complete-case/rebuild workaround
  and the interception limits for extended families, BAM and incomplete
  neighbourhood lists, whose upstream validation can precede family hooks.

* Accumulate shared predictor contributions to the Dirichlet and GPD REML
  Hessian and retain singleton predictor blocks in BFGS. Compute grouped
  NCV and QNCV gradients using the actual prediction rows and offsets.

* Preserve category probabilities in one-row cumulative-link predictions
  and stabilize derivatives for near-certain cloglog and loglog categories.
  Keep GPD's fitted scales and prediction standard errors on the exact log
  link. Stabilize ordinary ordered-beta BAM working steps and support
  response predictions from its discrete fits.

* Handle censoring in gamma residuals and omit zero-weight rows from
  censored gamma derivative calculations. Honor the formula intercept in
  the CMP and scalar censored families' null deviance. Improve small-shape
  Dirichlet and high-shape censored gamma derivatives.

* Stabilize beta-binomial diagnostic probabilities at high precision.
  Preserve missing rows in zero-modified negative binomial quantiles and
  draws and stabilize the zero-inflated likelihood at large logits.
