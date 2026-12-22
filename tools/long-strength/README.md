# Signal strength and concentration estimation

This is a paired follow-up to the Stage 3 calibration of
`dirmult_long()`. See the [protocol](PROTOCOL.md) for the study questions.
All counts are synthetic. Run the scripts from the Inlaws checkout.
The reference run uses mgcv 1.9-5 and R 4.6.2 with pkgload. Plotting
requires ggplot2 and ragg.

```sh
Rscript --vanilla tools/long-strength/fit.R /tmp/strength 1000 8
Rscript --vanilla tools/long-strength/verify.R /tmp/strength
Rscript --vanilla tools/long-strength/summary.R /tmp/strength
Rscript --vanilla tools/long-strength/local.R /tmp/strength
Rscript --vanilla tools/long-strength/midpoint.R /tmp/strength
Rscript --vanilla tools/long-strength/across.R /tmp/strength
Rscript --vanilla tools/long-strength/plot.R /tmp/strength
```

With a Stage 3 results directory, compare the 0.4 amplitude with the
previous 61-group study. The input file needed is `intervals.csv` with
the `dm_two61` rows.

```sh
Rscript --vanilla tools/long-strength/baseline.R /tmp/strength /tmp/inlaws-selected
```

The last two fitting arguments set replicates per amplitude and worker
count. For a smoke test, use 10 and 1 in a fresh directory. Optional
cell IDs such as `b04` can follow the arguments to fit.R, verify.R,
summary.R and local.R. Each replicate uses both concentration modes and
all three selectors. Windows uses a single worker. Counts are drawn
before forking. The fitting script checkpoints 100 paired draws at a time
and checks settings, indices and counts on reuse. Use a fresh directory
after changing the code, replication count or package versions.

## Implementation and checks

The generating equations use natural cubic splines through six
equally spaced knots. The c versus a log odds interpolate
−0.25 + 0.8 sin(2πx). The b versus a log odds interpolate
−0.1 + A cos(2πx), with A varying across designs. Both fitted smooths
are zero at 0.5 with separate category intercepts. All 241 independent
groups have 60 trials and the true Dirichlet concentration is 12.
The code reuses the generators from `tools/long-fixed-penalty` and
`tools/long-selected`, together with the latter's interval calculations.

The jointly estimated model uses the ordinary log concentration
intercept. The known model uses an offset of log(12) and no free
coefficient in the second predictor. This is a private study setup.
The public family expects a nonempty second coefficient block.
In mgcv 1.9-5 an offset-only second formula produces two invalid
indices for that empty block. The experiment checks that only the
mean design is present, sets the second index vector to integer(0),
validates the offset and retains the ordinary count, rank and
separation checks. This leaves 12 mean coefficients in both fits,
with a 13th coefficient only in the estimated model. The fixed predictor
is checked on every fitted and held-out row and its smoothing
derivatives must be zero. No interval is evaluated for a known constant.

The main loop skips the unrelated post-fit optimisation of null
deviance. A local copy of the small-count rising-factorial recurrence
evaluates identical inputs once, preserving arithmetic and summation
order. It is scoped to the study family. `verify.R` checks this against
the package routine and replays the first draw at each amplitude with
the original recurrence and full postprocessing. It compares fitted
and NCV log masses with an independent log-gamma calculation, and
perturbs both selected log penalties in the known model to check
coefficient, criterion and held-out predictor derivatives.

## Results

- The batch RDS files retain counts and fit components. `flags.csv`
  and `status.csv` track errors, warnings, convergence, residual
  coefficient steps calculated from independent scores, effective
  degrees of freedom, penalties and mean composition RMSE.
- `intervals.csv` and `points.csv` use the [Stage 3 definitions](../long-selected/README.md).
  The full log ratios include intercepts. A smooth alone is the
  contrast against x = 0.5. Its exactly zero anchor is omitted.
  `model_sp` includes mgcv's increment for smoothing uncertainty.
  `model` conditions on the selected penalties. Corrected jackknife
  covariances also have versions with and without the increment.
  Probability intervals use the delta method.
- `paired.csv` gives estimated minus known and, within each mode,
  adjusted minus conditional. For each pair, `change` is second minus
  first. Coverage, Monte Carlo SEs and changes use proportions. The
  clean subset requires both fits to be free of warnings, separation
  and outer convergence flags. `sites.csv` gives paired differences at
  each site for `model_sp`. The across-site sampling unit is the
  independent data set. Coverage is pointwise throughout.
- `edf.csv` stratifies adjusted model coverage descriptively by
  near-linearity. `local.csv` checks failed outer steps and the
  converged fit with the largest gradient per setting at ±0.1 in
  each log penalty. Negative changes favour an alternative. This is
  a finite local check. `verification.csv` records replay discrepancies.
- `midpoint.csv` is an exploratory check of which side of the truth
  misses at x = 0.5. It recomputes coverage from the category intercept
  alone. The centred diagnostic subtracts the mean error estimated from
  all other simulations at that amplitude, mode and method. It requires
  knowledge of the simulation truth.
- `across.csv` compares the full log(b/a), the smooth centred on the
  grid mean and the smooth anchored at 0.5. Each uses its own design
  contrast for both truth and uncertainty. `centred.csv` contains the
  additional sitewise estimates and `centred_rates.csv` retains the
  per-replicate coverage fractions used for paired differences. `vcov.csv` checks the reconstructed
  model covariances against ordinary fits with jackknifing disabled,
  using `vcov(m)` and `vcov(m, unconditional = TRUE)`.
- `baseline.csv` compares the estimated-concentration results at 241
  versus 61 groups with independent Monte Carlo errors. `strength.png`
  shows primary coverage and the paired changes.
