# inlaws <img src="man/figures/logo.png" align="right" height="160" alt="inlaws hex sticker with a family of three distribution characters" />

[![Lifecycle: experimental](man/figures/lifecycle-experimental.svg)](https://lifecycle.r-lib.org/articles/stages.html#experimental)
[![R CMD check](https://github.com/gam-mafia/inlaws/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/gam-mafia/inlaws/actions/workflows/R-CMD-check.yaml)
[![Test coverage](https://github.com/gam-mafia/inlaws/actions/workflows/test-coverage.yaml/badge.svg)](https://github.com/gam-mafia/inlaws/actions/workflows/test-coverage.yaml)
[![pkgdown](https://github.com/gam-mafia/inlaws/actions/workflows/pkgdown.yaml/badge.svg)](https://github.com/gam-mafia/inlaws/actions/workflows/pkgdown.yaml)

Documentation: <https://gam-mafia.github.io/inlaws/>.

Additional distribution families for **mgcv**.

**inlaws is highly experimental and largely untested.** All families are
currently marked as experimental. Interfaces, defaults, and behaviour may
change without notice, and fitted results may be incorrect. The existing
tests and checks provide only partial validation; they do not establish
reliability across datasets, model specifications, or fitting methods.
Independently validate results before relying on them.

Consult each family's help for parameterizations, limitations, and supported
fitting methods. Experimental markers will be removed from individual
families as their behaviour is confirmed and tested.

See the [family compatibility vignette](https://gam-mafia.github.io/inlaws/articles/family-compatibility.html)
for the current `gam()`/`bam()` and smoothing-selection support matrix, or run
`vignette("family-compatibility", package = "inlaws")` after installing with
vignettes. Building the vignette requires the Quarto CLI and the R package
**quarto**.

| Response | Family constructors |
| --- | --- |
| Beta mean and precision | `betals()` |
| Beta-binomial and zero-inflated beta-binomial | `beta_binomial()` (alias `betabinomial()`), `zibeta_binomial()` |
| Beta-negative binomial | `beta_nb()` |
| Censored gamma | `cgamma()`, `cgammals()` |
| Log-logistic mean and scale | `log_logistic()`, `log_logisticls()` |
| Generalized gamma mean, scale and shape | `gen_gammalss()` |
| Student-t location, scale and degrees of freedom | `scatlss()` |
| Several continuous responses (multivariate Student-t) | `mvt()` |
| Circular data such as wind direction or time of day | `von_mises()` |
| Censored generalized gamma | `cgen_gammalss()` |
| Censored log-normal | `clognormal()`, `clognormalls()` |
| Conway-Maxwell-Poisson | `cmp()`, `cmpls()` |
| Hyper-Poisson mean and dispersion | `hyper_poissonls()` |
| Cumulative-link and hurdle cumulative ordinal | `cumulative_link()`, `hurdle_cumulative()` |
| Adjacent-category ordinal | `adjacent_category()` |
| Sequential ratio ordinal | `continuation_ratio()`, `stopping_ratio()` |
| Dirichlet | `dirichlet()` |
| Multinomial | `multinomial()` |
| Multinomial with one row per category | `multinomial_long()` |
| Multinomial logistic-normal | `multinomial_logistic_normal()` |
| Dirichlet-multinomial | `dirmult()`, `dirichlet_multinomial()` |
| Dirichlet-multinomial with one row per category | `dirmult_long()` |
| Logistic-normal | `logistic_normal()` |
| Generalized Poisson | `gpoisson()` |
| Zero-inflated Poisson | `zipoisson()` |
| Weibull | `weibull()`, `weibulls()` |
| Poisson inverse Gaussian | `pig()`, `pigls()` |
| Negative binomial location and size | `nbls()` |
| Ordered beta | `ordbeta()` |
| Configurable zero/one inflated beta | `zoibetals()` |
| Extended-support beta for responses including zero and one | `extended_beta()` |
| Zero-inflated / hurdle negative binomial | `zinb()`, `zanb()` |
| Hurdle gamma and lognormal | `hurdle_gamma()`, `hurdle_lognormal()` |
| Generalized Pareto | `gpdlss()`, `gpd()` |
| Extended generalized Pareto | `egpdlss()` |
| Blended GEV location, spread and shape | `bgevlss()` |

```r
library("inlaws")

set.seed(1)
d <- data.frame(x = runif(300))
d$y <- rnbinom(300, mu = exp(1 + d$x), size = 3)
fit <- mgcv::gam(list(y ~ s(x, k = 6), ~ 1),
                 data = d, family = nbls(), method = "REML")
predict(fit, type = "response")
fit$family$rd(fitted(fit))
fit$family$qf(0.95, fitted(fit))
```

Use `multinomial_logistic_normal()` for grouped counts when the underlying
proportions vary between observations with the same predictors. Each row
has its own total and may include zero counts. The formula helper
`multinomial_logistic_normal_formula()` repeats a model for the mean log
ratios and by default adds an intercept for the shared log standard deviation.
To estimate separate standard deviations, use `dispersion = "category"`.
To pool them for selected categories, supply group numbers in response
column order. For example, `dispersion = c(1, 2, 1)` lets the first and third
categories share an SD while retaining their separate mean predictors.
For partial pooling, pass a `gam(..., fit = FALSE)` setup with separate log
SD intercepts to `multinomial_logistic_normal_pool()`. Fit the result with
`gam(G = pooled, method = "REML")`. This estimates the strength of shrinkage
towards a common log SD, or towards group means when `by` is supplied.
`multinomial_logistic_normal_covariance(fit)` returns the residual covariance
of the log ratios for each prediction row.

Set `rank = 1` to allow categories to vary together after accounting for
the mean predictors. Each sample has an independent standard normal score.
The likelihood integrates over that score and estimates the loadings as
coefficients of the model. For example, with a matrix of counts in
`dat$counts` and predictor `dat$x`, fit a separate smooth for each mean log
ratio, a common residual SD and one factor.

```r
fam <- multinomial_logistic_normal(ncol(dat$counts) - 1L, rank = 1)
forms <- multinomial_logistic_normal_formula(counts ~ s(x, k = 5), fam)
fit <- mgcv::gam(forms, data = dat, family = fam,
                 method = "REML", optimizer = "efs")
multinomial_logistic_normal_loadings(fit)
head(multinomial_logistic_normal_scores(fit))
```

The scores describe the observed samples. A simultaneous sign reversal of
the scores and loadings represents the same model.

For a two-dimensional residual ordination, set `rank = 2`. A preliminary
fit selects two categories to orient the axes. To specify them yourself,
supply `anchors` as a pair of column indices or names excluding the
reference. Here the two factors share the model with a common independent
SD, which requires at least four categories.

```r
two <- multinomial_logistic_normal(ncol(dat$counts) - 1L, rank = 2)
forms <- multinomial_logistic_normal_formula(counts ~ s(x, k = 5), two)
ord <- mgcv::gam(forms, data = dat, family = two,
                 method = "REML", optimizer = "efs")
ord$family$anchor.categories
B <- multinomial_logistic_normal_loadings(ord, rotation = "principal")
u <- multinomial_logistic_normal_scores(ord, rotation = "principal")
plot(u$mean, asp = 1, xlab = "Factor 1", ylab = "Factor 2")
u$covariance[1, , ]
```

Use the same rotation for the loadings and scores. The score covariance
describes uncertainty for one sample conditional on the fitted coefficients.
To compare with another fit in the same category order, use
`rotation = "procrustes", target = B` in both helpers.

For three axes use `rank = 3` and at least five categories with a common
estimated SD. The first anchor loads only on the first axis and the
second only on the first two axes. The third anchor sets the sign of the
third axis for reporting. Use `ord$family$anchor.categories` to inspect
the anchors or supply three names or indices in `anchors`. The formula
helper appends `3 * K - 3` loading intercepts.

The default product rule uses `factor_nodes^rank` points per sample.
Seven nodes per axis give 49 points for two factors and 343 for three.
For three to five factors, use `sparse_level` instead of `factor_nodes`
to fit with a nested sparse grid. For four or five factors, try
`sparse_level = 5` and REML with `optimizer = "efs"`. Check the stability
of predictions, smoothing parameters and covariance at a second
integration order before interpreting the factors.

For an [OpenMP build](#openmp-builds), pass
`control = mgcv::gam.control(nthreads = 4, ncv.threads = 4)` to `gam()`
to use up to four threads. The family uses `nthreads` for quadrature and
factor calculations during fitting and `ncv.threads` for the extra NCV
and QNCV calculations. The neighbourhood deletion solves remain serial.
Both settings default to one, suitable when fitting models in parallel.

REML with BFGS computes the traces needed for smoothness selection
during integration, avoiding storage of all third derivatives. REML
with EFS avoids the third derivatives entirely.

NCV and QNCV process third derivatives in blocks, targeting 64 MiB
per array. For example, with 70 categories,
a common SD and two factors, the default is five observations per block.
With three factors the default falls to two. The family can also split
large integration grids within a single observation for three to five factors.
NCV and QNCV keep each neighbourhood intact in a second pass. With
factors the default retains up to one initial block within 64 MiB to
reuse compatible derivatives. Set `ncv_cache` in MiB to change the
budget or use `ncv_cache = 0` to recompute all blocks. The active block
and coefficient derivatives need additional memory. If the entire array
fits comfortably, set `ncv_block_size = Inf` for one pass.

`predict(fit, type = "response")` averages proportions over fresh residuals.
Multiply each row by its total for expected counts. For the composition at
the mean log ratios, use `multinomial_logistic_normal_center(fit)`. To score
observed count vectors at new predictor values, use
`multinomial_logistic_normal_log_mass(fit, y, newdata)`.

`ordbeta()` response predictions now return a matrix ordered `mu`, `p0`, `pI`,
`p1`, `mean`: the conditional interior beta mean, probabilities of zero/interior/one,
and the complete response mean `p1 + pI * mu`. This replaces the previous mean
vector; use `predict(fit, type = "response")[, 5]` or `predict_ordbeta(fit)` for
that vector. The helper also selects `"conditional"` or named `"probabilities"`
and restores column names that mgcv may discard. Prediction standard errors
treat fitted precision and active cutpoints as fixed, including with
`unconditional = TRUE` (which only requests a smoothing uncertainty correction
to coefficient covariance). Link predictions and the interior means stored in
`fitted.values` retain their existing representation.

`zoibetals(inflation = "both")` complements `ordbeta()` with separate
predictors for the interior beta mean, precision, and endpoint membership.
Use `"zero"` or `"one"` for one active endpoint. Formula order is mean,
precision, then zero and/or one logits relative to the interior; `~ 1` is
allowed for every parameter. `predict_zoibetals()` returns named
component parameters, probabilities, or complete response moments. It supports
REML with EFS and randomized quantile diagnostics. See `?zoibetals` and
`inst/examples/zoibetals.R` for a reproducible comparison with `ordbeta()`.

`scatlss()` adds symmetric Student-t location, scale and degrees-of-freedom
predictors to `gam()`. Supply three formulae, for example
`list(y ~ s(x), ~ z, ~ x)`, or use `~ 1` for global scale or df.
The fixed links are identity, log and `nu = min.df + exp(eta_nu)`, with
`min.df = 3` by default and finite `min.df > 2` required. Response predictions
contain `mu`, `sigma`, `nu`; sigma is a scale, with response variance
`sigma^2 * nu / (nu - 2)`. The tests cover REML with Newton and BFGS
and NCV/QNCV with BFGS. If removing missing rows corrupts explicit
neighbourhoods, the error explains how to clean the data and rebuild `nei`. See
`?scatlss`, the compatibility vignette, and `inst/examples/scatlss.R` for
covariate-dependent tail weight and limitations.

`hurdle_gamma()` and `hurdle_lognormal()` model genuine zeros and positive
continuous responses. In `gam()`, use `list(y ~ s(x), ~ s(z), ~ s(w))` to
model the arithmetic mean of the positive responses with a log link,
dispersion with a log link, and the probability of zero with a logit link,
in that order. Gamma dispersion `phi` is the reciprocal of the shape.
Lognormal dispersion `sigma` is the standard deviation on the log scale.
Response predictions give `mu`, `phi` or `sigma`, `p0`, and the overall mean
`(1 - p0) * mu`. Both families support REML, NCV, and QNCV in `gam()`.
For measurements censored at a detection limit, use `cgammals()` or
`clognormalls()`.

The package contains families and their distribution callbacks, without general
simulation or quantile wrappers for fitted models. Callback parameter scales and
matrix-response support differ by family. Check each family help page for
log-probability arguments, supported tail options, and
whether its inputs are response- or link-scale parameters. Mathematical
notes are under `inst/maths`, and optional external comparisons under
`inst/validation`. The existing mgcvUtils `clognorm()` and smooth constructors
are outside this package's scope.

## Development

### OpenMP builds

The package uses the C OpenMP settings from R's build system. On
Linux and macOS, `configure` calls [an R script](tools/configure.R)
that builds a small shared library with `R CMD SHLIB`, loads it in a
separate R process and runs a parallel loop. If the standard flags fail
on macOS, it tries `-Xclang -fopenmp` and `-lomp`. Building from source on
macOS may require installing the [OpenMP headers for the local Xcode
toolchain](https://mac.r-project.org/openmp/). Binary users do not
run the probe. Windows uses `src/Makevars.win` with Rtools.

If OpenMP is unavailable the package works with one thread. To select
a serial build explicitly on Linux or macOS, install from source with
`R CMD INSTALL --preclean --configure-args=--disable-openmp .`.
Use `--preclean` when switching configurations in an existing checkout.

### Running tests

The test suites target the current CRAN release of **mgcv**. GitHub Actions
requests it explicitly because the version bundled with R can be older.
For local runs, install the current **mgcv**, **tinytest** and the remaining
package dependencies, then run these commands from the repository root.

| Command | Tests |
| --- | --- |
| `make test` | Primary suite used by `R CMD check` |
| `make test-secondary` | Extended model and numerical comparisons |
| `make test-full` | Both suites |

The runner installs the current checkout once in a temporary library and
reports timings by file. It uses up to four workers by default. Set
`TEST_CPUS=1` for serial execution or increase it to use more local cores.
`TEST_PATTERN` selects file names by regular expression. To run both suites
for hyper-Poisson or for the four extended families, use the corresponding
command below.

```sh
make test-full TEST_PATTERN=hyper-poisson TEST_CPUS=6
make test-full TEST_PATTERN=extended-family TEST_CPUS=6
make test-full TEST_PATTERN='cmpls|pigls' TEST_CPUS=6
```

Without Make, run `Rscript --vanilla tools/run-tests.R full` with `primary`,
`secondary` or `full` as the last argument. The same environment variables
apply.

- **Primary** tests in `inst/tinytest/` check numerical results and a small
  number of representative models. For hyper-Poisson this includes the
  distribution, derivatives, REML fits with varying and constant dispersion,
  and numerical checks of NCV and QNCV scores at fixed smoothing parameters.
  For `cgamma()`, `clognormal()`, `cmp()` and `gpoisson()`, they cover
  discrete BAM with fixed dispersion and comparisons with standard families.
  The weighted GAMs in this comparison estimate dispersion by REML for
  `cgamma()`, `clognormal()` and `gpoisson()`.
  `tests/tinytest.R` runs the primary files during `R CMD check`.
  For example, `zipoisson()` checks the NCV and QNCV scores at fixed
  smoothing parameters against an independent mixture likelihood and
  its quadratic approximation. `cmpls()` and `pigls()` check
  NCV scores at fixed smoothing parameters against independently evaluated
  probabilities and compare the predictions with exact deletion refits.
- **Secondary** tests in `tools/secondary-tests/` cover more expensive cases.
  Hyper-Poisson examples include comparing REML optimisers, selecting
  smoothness by NCV and QNCV, checking gradients against refits, and testing
  shared predictors and weights. The extended-family tests add the weighted
  CMP fit with estimated dispersion, other GAM and BAM fitting methods,
  leave-one-out comparisons and checks that reusing a family preserves
  earlier fits.
  Other weekly files compare optimisers, select smoothing parameters by
  leave-one-out and grouped cross-validation, and check derivatives using
  repeated fits. These files stay out of the source package.
  GitHub Actions runs them on `main` every Monday at 03:23 UTC on Ubuntu with
  R release and R devel. The workflow can also be started manually.

Name new **tinytest** files `test-*.R`. Explain what each model exercises and
how the expected result was obtained. Keep one statement per line and use
`info` to identify individual cases in loops. Each file should run on its
own and record at least one expectation.

### Checking the package

Run the following commands from the repository's parent directory.

```sh
R CMD build inlaws
R CMD check --no-manual inlaws_0.0.0.9001.tar.gz
```

Regenerate documentation with `roxygen2::roxygenise("inlaws")` after editing
roxygen comments. See `MIGRATION.md` for provenance and original attribution.

GitHub Actions runs `R CMD check` on Linux, macOS, and Windows. The coverage
workflow runs the primary suite with **covr**, reports the percentage in the run
summary, and uploads XML, CSV, and RDS coverage reports as the `coverage`
artifact. No external coverage service or token is required.

The independent `brms-validation` workflow compares the Dirichlet likelihood,
conditional means, and generated Stan parameterization with **brms** on Linux.
It runs for changes to R code, package metadata, validation scripts, or its
workflow, and can also be started manually. It runs independently of the
ordinary checks, coverage, and site build, which do not require **brms**.
To run the comparison locally, install **brms** explicitly with
`install.packages("brms")`, install the current **inlaws** package, and run
`source("inst/validation/dirichlet-brms.R")`. No Stan compilation or sampling
is performed by this comparison.

Build the documentation locally with `pkgdown::build_site()` (requires
**pkgdown** and Quarto). The pkgdown workflow builds pull requests and uploads
a `pkgdown-preview` artifact; pushes to `main` build and deploy the site to
GitHub Pages. The repository's Pages publishing source must be **GitHub
Actions**. All workflows can also be run manually from the Actions tab.

## Fitted-model diagnostics

Every family supplies a `gratia_diagnostics(mu, wt, scale, y, eta)` function
for gratia's extensible diagnostic interface. It describes the complete response
distribution at fitted parameters, including response moments and count or
endpoint masses. Multivariate families retain response-column dependence in
joint draws. Constructing and fitting inlaws families does not require gratia.
See `?family_diagnostics` for moment conditions and componentwise checks.

For `multinomial_long()` and `dirmult_long()`, each sample contributes one
deviance residual to `residuals(fit)`. Diagnostic plots use the count margins,
one per category row. Simulating the entire sample preserves its total.
Use `grouped_response_draws()` for joint draws at supplied coefficients.
With new data, supply all categories and a total for each sample in order
of first appearance.

When samples are independent, `n_compositions(fit)` counts the samples
with positive weight. Use `composition_bic(wide, long)` to compare models
on that basis. The standard `BIC()` counts design rows, which depend on
the layout. For whole-group jackknife fits, `long_jackknife_covariance(fit)`
extracts the deletion covariance before the correction for smoothing bias.
By default that correction depends on the units and coding of the
coefficients. To base it on fitted category probabilities, try
`long_nei(group, category, jackknife = TRUE, jackknife_scale = "probability")`.
Both long-format prediction helpers accept `se.fit = TRUE, unconditional = TRUE`
to include smoothing parameter uncertainty when available.

With a version of gratia that supports the `gratia_grouped()` callback,
`gratia::fitted_values(fit)` returns category probabilities and
`gratia::fitted_values(fit, quantity = "expectation")` returns expected counts.
`gratia::posterior_samples(fit)` and `gratia::appraise(fit, ppcheck = TRUE)`
draw counts jointly. These predictions condition on fitted random effects.
For `dirmult_long()`, `gratia::fitted_values(fit, scale = "link")` and
`gratia::fitted_samples(fit, scale = "link")` report the category logit
and the group's log concentration. Both ordinary and scalable residual
plots use the fitted category probability on the horizontal axis.

Censored families use observed intervals for PIT and quantile residuals.
Traditional simulated QQ or worm references need the known observation rule:

```r
library("inlaws")
f <- cgamma(theta = 0.6, observe = censoring_process(lower = 0.4, upper = 4))
```

The limits in `censoring_process()` are scalars shared across observations, so
they remain aligned after subsetting and missing-row removal. Unknown censoring
rules cannot be recovered from realised exact observations. Public response
samplers continue to draw the uncensored response distribution.
