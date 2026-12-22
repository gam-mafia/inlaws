# Unpenalised long-format recovery study

This is Stage 1 of the validation of `multinomial_long()` and `dirmult_long()`.
It checks coefficient recovery, observed-information covariance and interval
calibration under correct specification. The models have no smooths, random
effects or estimated loadings. See `PROTOCOL.md` for the evaluation criteria
recorded before the simulation.

## Reproduce

From the Inlaws checkout with mgcv, pkgload, ggplot2, patchwork and ragg,
run the following in a fresh output directory.

```sh
Rscript --vanilla tools/long-unpenalised/run.R /tmp/inlaws-stage1 2000 4 5000
```

The arguments are the output directory, number of data sets per setting,
workers and extended replication count. On Windows the script uses one
worker. For a short run use 10 data sets and omit the final argument.
The full experiment fits 57,000 data sets and can take some time. The
10-case reference check is included even in a short run.

The deterministic test in `inst/tinytest/test-long-likelihood-identities.R`
runs separately from this simulation. It covers the entire sample space
for small totals and compares both derivative paths with expectations
computed using sequential binomial and beta-binomial masses.

## Design

`design.R` defines 24 settings. Each has 31, 121 or 481 independent
compositions over a fixed x grid from −1 to 1. Category a is the reference.

- The intercept model has log odds −0.3 for b and −0.6 for c.
- The linear model adds respective slopes 0.65 and −0.5 for x.
- The two-covariate model adds respective slopes −0.4 and 0.35 for
  z = cos(πx). The design includes both columns and is full rank.
- The rare-category model changes the c intercept to −3.6.

The first two designs have totals of 60 and constant Dirichlet–multinomial
concentration 12. The other designs cycle through totals of 10, 25, 40,
65 and 80 and use log concentration log(12) + 0.65 z. All parameters are
estimated. The extended settings are the two rare-category fits at 31
samples and the 31-sample two-covariate Dirichlet–multinomial. The larger
replication count follows up small-sample behaviour seen in the initial
2,000 draws. Extending a setting retains all earlier draws in order.

## Calculation

- `fit.R` reuses a fixed design in `mgcv::gam()`. It skips the separate
  null-deviance optimisation in a private copy of the Dirichlet–multinomial
  postprocessing callback. Initialisation, estimation, covariance and
  concentration warnings run normally. No package function is changed.
- `check.R` uses the ordinary callback and prediction helpers on one
  example per setting. `reference.R` uses the first ten saved examples
  per setting for independent likelihood and covariance checks.
- `summary.R` compares the empirical covariance with the average estimated
  covariance, retaining both diagonal and off-diagonal entries. The
  covariance MCSE uses paired cross-product differences. The reported SE
  ratio is the root mean fitted variance divided by empirical SD. Error
  is estimate minus truth. `miss_low` means the interval lies below the
  truth. Each coverage MCSE uses independent data sets.
- The prediction grid consists of x = −1, 0 and 1 with matching z. For
  `logit_c`, the target is log(p(c)/(1 − p(c))). This differs from the
  model coefficient for log(p(c)/p(a)). The logit and log-concentration
  intervals can be transformed back to their natural scales. The widths
  for these prediction targets are reported after back-transformation.
- `support.R` checks a sufficient condition for separation in this design.
  The `finite` summaries retain all returned finite fits with positive
  coefficient variances. `clean` also excludes warnings and `screened`
  additionally excludes confirmed separation. Per-target invalid estimates
  or standard errors are counted separately. `replay.R` demonstrates the
  first such rare-category case using a fresh full fit when one exists.
  It checks for the warning and `fit$long.separated` flag. These were
  introduced after the original study, so rerunning now also excludes
  these cases from `clean`.
- `known.R` isolates the effect of estimating the mean composition on the
  common log concentration. It holds the true probabilities fixed in the
  two constant-concentration designs. This is a diagnostic control.
- `plot.R` shows nominal 95% pointwise Wald coverage with approximate
  95% Monte Carlo intervals. The coverage axes differ between panels.

## Output

Start with `status.csv`, `targets.csv`, `covariance.csv` and `coverage.png`.
`checks.csv` and `reference.csv` contain numerical discrepancies.
`known-mean.csv` compares concentration estimates on the same simulated
counts. `flags.csv` and `design.csv` contain fit diagnostics and seeds.
Each `fits_*.rds` stores the coefficients and full covariance matrices.
Files named `case_*.rds` contain the independent reference examples.
The replication is conditional on the fixed design. These experiments
do not establish the performance of penalised smooths, model selection
or prediction of new random effects.
