# Selecting smoothing parameters in long-format families

This is Stage 3 of the calibration study of `multinomial_long()` and
`dirmult_long()`. See [PROTOCOL.md](PROTOCOL.md) for the plan. The
experiments use only synthetic data. They do not change the families,
the optimisers or any default penalties.

## Reproduce

Run from the Inlaws checkout with mgcv and pkgload. Plotting also uses
ggplot2 and ragg. Choose a fresh directory for a new experiment.

```sh
Rscript --vanilla tools/long-selected/fit.R /tmp/inlaws-selected 2000 8
Rscript --vanilla tools/long-selected/summary.R /tmp/inlaws-selected
Rscript --vanilla tools/long-selected/verify.R /tmp/inlaws-selected
Rscript --vanilla tools/long-selected/local.R /tmp/inlaws-selected
Rscript --vanilla tools/long-selected/edf.R /tmp/inlaws-selected
Rscript --vanilla tools/long-selected/profile.R /tmp/inlaws-selected 2
Rscript --vanilla tools/long-selected/swap.R /tmp/inlaws-selected 3
Rscript --vanilla tools/long-selected/plot.R /tmp/inlaws-selected
```

With a matching Stage 2 output directory, run the paired comparison.

```sh
Rscript --vanilla tools/long-selected/benchmark.R /tmp/inlaws-selected /tmp/inlaws-fixed
```

The last two fitting arguments are the number of data sets per setting
and the number of workers. Use 10 and 1 for a short run. On Windows,
the scripts use one worker. The penalty exchange needs an even number
of replicates. The full run involves 36,000 selections and 24,000
fixed-penalty refits for that follow-up, plus the numerical checks.

The simulation uses the generator in `tools/long-fixed-penalty/design.R`.
Counts are generated before parallel fitting. The first draw does not
depend on the worker count. The fitting script checkpoints 200 data sets
at a time. Resume an interrupted run with the same command, code and
package versions. Saved settings, indices and counts are checked on reuse.
Use a new directory when changing the number of replicates or the code.

## Designs and fitting

Each independent group has 60 trials in categories a, b and c. The fixed
grid runs from 0 to 1. The generating functions interpolate the sine and
cosine at six equally spaced knots with natural cubic splines. The c
versus a log odds are −0.25 plus 0.8 times the sine spline. In the
one-smooth design the b versus a log odds are constant at −0.1. In the
two-smooth design add 0.4 times the cosine spline to the latter. The
fitted basis represents these functions exactly. Each smooth is zero at
0.5 and has a separate category intercept. The Dirichlet–multinomial
fits estimate a log concentration intercept. The generating concentration
is 12. No random effects or estimated loadings are used.

Each replicate receives all three selectors. NCV and QNCV use one
whole-composition deletion per group. `gam(G = ...)` reuses a setup
and is passed the expanded neighbourhoods explicitly. The study skips
the separate post-fit Dirichlet–multinomial null-deviance optimisation.
`verify.R` repeats the first draw of each setting using ordinary formulas,
the full post-fit callback and separate jackknife calls. It checks fitted
coefficients, penalties, covariance matrices, probabilities and standard
errors against the study results. The primary regression test
`inst/tinytest/test-long-selected-penalties.R` also compares both coefficient
derivatives with fixed-penalty refits and checks the covariance increment
on switching jackknife scales.

## Covariance and inference

- `model` uses the Bayesian covariance conditional on the selected
  penalties. In an adjusted NCV or QNCV fit it is stored in
  `attr(m$Ve, "Vp")`.
- `raw` is the uncorrected one-step whole-group deletion covariance J.
- `coefficient` uses mgcv's positive-definite adjustment of J plus a
  multiple of the difference between the model covariance and Ve. Its
  multiplier is the ratio of coefficient variance traces.
- `probability` uses J directly and computes the multiplier on the fitted
  probability scale. It scales the correction for all coefficients.
- `_sp` adds the smoothing-uncertainty increment from mgcv. For both
  jackknife scales this is the same matrix difference, Vc minus Vp, as in
  the corresponding model fit. Missing adjustments are recorded rather
  than replaced with the conditional result.

Intervals use normal quantiles. The delta method gives the standard errors
of probabilities and their differences. The main estimand is the full
log ratio, including its intercept. Smooth-only intervals omit the exact
zero constraint at x = 0.5. Sitewise coverage uses the corresponding
truth at each x. Average coverage first takes the fraction of sites
covered for each simulated data set. Its Monte Carlo SE is based on
independent data sets. These are pointwise intervals. They do not aim to
cover every location simultaneously.

## Outputs and diagnostic checks

- The batch RDS files retain the counts, fits and covariance components.
  `flags.csv` records warnings, outer termination, availability of
  uncertainty corrections, penalties and effective degrees of freedom.
  Each smooth has a linear null space. A smooth EDF below 1.05 is called
  near-linear. `status.csv` includes the RMSE of the three predicted
  mean probabilities over groups, categories and replicates.
- `intervals.csv` gives coverage, mean widths and recovery statistics.
  Primary results use all usable fits. Clean summaries also require full
  outer convergence, no warnings and no separation. `mean_centred` checks
  intervals against the empirical mean at each site as a descriptive
  diagnostic. `points.csv` and `coverage.png` show location effects.
- `paired.csv` reports the first option minus the second on the same
  data sets. The paired comparison in `benchmark.csv` is the conditional
  selected fit minus the Stage 2 fixed-penalty fit. The script checks
  matching seeds and reproduces endpoint replicates.
- `verification.csv` compares the study calculations with ordinary fits.
  `analyse.R` independently evaluates the penalised coefficient score
  and records the largest absolute remaining Newton update.
  `local.csv` profiles every non-converged outer fit and the largest
  gradient among the converged fits per setting and method. The reported
  change is the fixed-penalty score after moving one log penalty by ±0.1
  minus the score at the selected values. This only tests local moves.
- `edf.R` and `profile.R` are follow-up diagnostics. The former reports
  61-group coverage and RMSE by near-linear status for each log ratio in
  `edf.csv`. These data-selected strata are descriptive. The latter checks
  the Dirichlet–multinomial near-linear choices at six smaller multipliers
  (0.1 through 10,000 by factors of ten), holding the other multiplier
  fixed where relevant. In `profile.csv`, negative changes favour the
  alternative. The file is absent if no near-linear estimates occurred.
- `swap.R` is a follow-up check of selection dependence. Exchange the
  entire vector of penalties between successive independent data sets at
  61 groups and refit with fixed penalties. This preserves the distribution
  of penalties while separating selection from response estimation.
  `swap-summary.csv` reports exchanged minus original conditional results.
  Monte Carlo SEs use independent pairs. `swap-flags.csv` records refit
  failures and warnings. This diagnostic is not an alternative estimator.
