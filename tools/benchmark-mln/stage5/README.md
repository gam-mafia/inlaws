# Many smooths in multinomial count GAMs

This extends the [native-code benchmarks](../README.md) to a separate cubic
regression spline for every non-reference category. All results use synthetic
data and the default family implementation in inlaws 0e9142d. The main
comparison uses 30 categories. The 70-category runs include selected fits
and short profiles.

**For faster NCV and QNCV, focus on forming derivatives in the deletion
routine.** For two factors at 30 categories, a repeated loop over predictors
took 97.6% of the CPU time inside `mgcv`'s `ncvls` in a two-neighbourhood
probe. The conjugate-gradient solves took 2.2%. **For EFS, focus on
quadrature.** It accounted for 93.7% of the samples in a full two-factor
profile.

## Fitting costs

Cells show **fit CPU seconds / peak resident MiB**. Each fitted mean has
its own smoothing parameter. The multinomial logistic-normal (MLN) models
estimate a common independent logit SD, with zero, one or two additional
residual factors. EFS and BFGS both select smoothing parameters by REML.
NCV and QNCV use BFGS.

| 30 categories, 105 samples | REML with EFS | REML with BFGS | NCV | QNCV |
| --- | ---: | ---: | ---: | ---: |
| Multinomial | 0.36 / 258 | 63.64 / 365 | 248.86 / 376 | 254.58 / 382 |
| Dirichlet-multinomial | 0.61 / 283 | 25.19 / 399 | 152.86 / 420 | 127.39 / 393 |
| MLN, common SD | 1.52 / 254 | 6.40 / 298 | 58.77 / 312 | 56.52 / 307 |
| MLN, one factor | 24.22 / 316 | 92.67 / 535 | 791.58 / 510 | 1032.73 / 543 |
| MLN, two factors | 177.02 / 384 | 446.84 / 578 | 2535.32 / 706 | 2432.60 / 694 |

All 20 fits reached full convergence. EFS was fastest for every family.
QNCV took more time than NCV for the one-factor fit (149 versus 98 outer
iterations) and slightly less time for the two-factor fit (68 versus 67).
Both criteria require the same deletion updates.

The [timings](results/fits.csv) also give wall times, model dimensions,
outer iterations, effective degrees of freedom, objective values and worker
status. Each row represents a separate single-threaded R process, running
on arm64 macOS with R 4.6.2 and mgcv 1.9-5. Several processes ran at once.
Comparisons use user plus system CPU time for `gam()`, including smoothing
selection, post-processing and null fit. Peak resident memory covers the
whole process including startup, preparation and saving the fit. Scoring
runs separately. Small differences in single-run measurements are noisy.

### 70 categories

EFS completed in 2.42, 4.13, 6.63, 96.97 and 609.88 CPU seconds respectively
for the multinomial, Dirichlet-multinomial, common SD, one-factor and
two-factor models. BFGS REML completed for the common SD model in 68.40 CPU
seconds. The two-factor EFS worker encountered a script parsing error after
writing the fit when the runner was edited during execution. This is
flagged in `worker_error`. The saved model had full convergence, all 69
smoothing parameters, finite coefficients and covariance, and a maximum
difference of 8.9e-16 between fitted and recomputed links. Three affected
30-category runs were repeated cleanly with identical coefficients,
smoothing parameters and objectives. Those results use the clean runs.

Other 70-category workers were stopped early. Rows marked `short` or
`budget` give partial process measurements only. No 70-category NCV or
QNCV fit was run to convergence. These timings cannot be extrapolated
directly to complete fits.

## Where the time goes

* In complete 30-category EFS fits, the compiled quadrature accounted for
  79%, 90% and 94% of CPU samples at ranks 0, 1 and 2. The null fit
  accounted for 25%, 32% and 30%, overlapping the quadrature work.
  Avoiding repeated identical null fits could help when comparing
  specifications with the same null model, response, weights and offsets.
* In the complete 30-category common SD QNCV profile, `ncvls` accounted
  for 71% of samples. It took 63% in the first 100 CPU seconds of
  one-factor NCV and 38% in the first 100 CPU seconds of two-factor QNCV.
  Cold starts include substantial work fitting the initial coefficients.
  The latter profile includes only two trace records.
* For 70 categories, the common SD NCV and QNCV profiles spent 93% and
  92% in `ncvls`. The first 100 CPU seconds of one-factor NCV
  spent 70% there and ended before the first trace record. The first
  three calls for BFGS REML spent 60%, 61% and 65% of samples on quadrature
  and, at ranks 1 and 2, another 15% and 24% on compiled factor moments.
  In the multinomial and Dirichlet-multinomial BFGS profiles, the shared
  R coefficient derivatives accounted for 80% and 54% respectively.
* Initialisation is expensive. In mgcv 1.9-5, `bfgs()` evaluates the
  gradient and then perturbs each log smoothing parameter by 1e-4 to
  initialise its inverse Hessian. This takes 30 or 70 gradient evaluations
  before the first BFGS step in these examples. The [limited runs](results/gradients.csv)
  stop after three family calls for gradient calculation. The first
  timestamp includes startup. The next two calls took 26.6 and 23.8
  CPU seconds for 70-category common SD QNCV. A trace record counts a
  printed inner fit, which can include a line-search evaluation.
  Only `iter` on a completed fit counts outer iterations.

Profiles use separate workers with private copies of the family callbacks.
A labelled R frame identifies each native call and includes its entry and
argument evaluation. [Exclusive categories](results/profiles.csv) assign
each CPU sample once, with garbage collection taking precedence.
[Inclusive phases](results/phases.csv) overlap. Rprof's nominal interval is
5 ms. Multiplying sample count by the interval can understate actual CPU
time. Use the percentages for attribution and the uninstrumented runs for
timings. In all seven matched complete [profiles](results/checks.csv),
coefficients, smoothing parameters and criteria agreed exactly.

### Isolating the deletion cost

At the common SD EFS solution, hold the data, coefficients, penalised
Hessian and two three-row neighbourhoods fixed. Change only the number of
smoothing directions. At 70 categories, moving from 1 to 69 directions
increased median coefficient derivative time from 0.042 to 0.811 CPU
seconds and QNCV callback time from 0.029 to 1.293. The score, first
gradient component and held-out links agreed exactly across the
[measured direction counts](results/directions.csv). The five replicates
per size alternate the order of the direction counts.

The [native probe](results/solver.csv) times just the deletion routine in a
temporary copy of mgcv 1.9-5. It uses both three-row neighbourhoods above,
all smoothing directions and an unblocked derivative array at the EFS
solution. The table shows medians of three calls. The remaining share
includes initial matrix-vector products, setup and prediction.

| Categories | Factors | Linear predictors | Derivative loop | CG solves |
| ---: | ---: | ---: | ---: | ---: |
| 30 | 0 | 30 | 61.4% | 34.7% |
| 30 | 1 | 59 | 91.2% | 7.9% |
| 30 | 2 | 87 | 97.6% | 2.2% |
| 70 | 0 | 70 | 91.2% | 7.9% |

The timer includes the loop's third-derivative contraction, Hessian
and design products, and updates. All 12 probes reproduced the installed
routine's scores, gradients, held-out links and their derivatives,
gradient cross-products and iteration counts. Timing overhead matters most
for the shortest case (about 23 ms).

For each deleted row, the loop visits every ordered triple of linear
predictors for every smoothing direction. A candidate optimisation is to
contract the third derivatives with the change in predictors once per
deleted row and neighbourhood. The resulting symmetric matrix could be
multiplied by the matrix of all predictor derivatives. For L predictors
and S directions this part would cost O(L³ + SL²) instead of O(SL³).
The rest of the deletion calculation, signed Hessian and existing
convergence checks would still be needed. This is a proposed optimisation.

For the [two-factor replay](results/replay.csv), use all 35 neighbourhoods
and all 29 smoothing directions at the 30-category EFS solution. A QNCV
score and gradient took 26.02 CPU seconds with the automatic 73-row block
and 24.03 with the full packed array (91 MiB). The native deletion routine
accounted for 78% and 86% of samples. Regenerating third derivatives during
the blocked callback accounted for 11%. Scores, gradients, held-out links
and their derivatives agreed within 9.1e-13. This isolates one evaluation
at fixed coefficients. It excludes the outer search. The reconstructed
inverse penalised Hessian agreed with `Vp` within 3.1e-13 in both probes.

## Recovery and prediction

One simulated community per size gives a descriptive comparison. Both have
two independent standard normal factors, independent logit SD 0.32 before
taking contrasts, and a mixture of linear and sinusoidal trajectories.
The first category is the reference. Totals vary from 85 to 200. Training
samples contain 24.3% zero entries at 30 categories (105 samples) and
41.9% at 70 (180 samples). For NCV and QNCV the neighbourhoods are
consecutive disjoint triples of whole samples, with the same rows deleted
and predicted and `jackknife = FALSE`.

All mean predictors use `s(x, bs = "cr", k = 4)`. Log SD, loading and
Dirichlet precision predictors are intercepts. The default MLN integration
uses 15 nodes for the log-rate and independent-error rules, 11 nodes for
one factor or 7 per factor for two. A sensitivity check increased the
orders to 25 and either 21 or 11 per factor at the same coefficients.
Across 12 evenly spaced test rows per fit the largest change in joint
log mass was 2.47e-8. This checks selected rows at fixed parameters.

Test samples have the same covariate values and fresh totals, latent
variables and counts. We evaluate each whole test composition using its
joint log mass, integrating out new residuals in the MLN family. The
target expected proportions use 32,768 independent antithetic pairs
with common random numbers across covariate values. The reported log
mass includes the multinomial coefficient. Higher is better.

| 30 categories, EFS | Mean test log mass | Proportion RMSE | Smooth RMSE | Smooth coverage | Covariance RMSE | Loading RMSE |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Multinomial | −69.935 | 0.00727 | 0.283 | 61.5% | 0.205 | — |
| Dirichlet-multinomial | −60.141 | 0.00740 | 0.288 | 72.2% | 7.395 | — |
| MLN, common SD | −58.368 | 0.00727 | 0.280 | 75.9% | 0.228 | — |
| MLN, one factor | −57.152 | 0.00768 | 0.280 | 74.7% | 0.118 | 0.205 |
| MLN, two factors | −55.518 | 0.00736 | 0.288 | 70.0% | 0.085 | 0.098 |

For the 30-category two-factor model the mean log masses were −55.518
(EFS), −55.524 (BFGS), −55.515 (NCV) and −55.515 (QNCV). On this one
test set, changing the smoothness criterion made little difference to
this score. The four methods covered only 69–71% of centred smooth points
and 80–82% of links including the intercept.

With this two-factor truth, the second factor improved the EFS test log
mass at both sizes. Smooth recovery and expected proportion errors did
not show the same ordering. The two-factor fits estimated SDs of 0.302
and 0.313. The 70-category EFS loading error fell from 0.207 with one
factor to 0.106 with two, while covariance error rose from 0.132 to 0.137.

The [full metrics](results/metrics.csv) report several different targets.

* `link_*` includes intercepts. MLN targets latent mean log odds. The
  others target log ratios of expected probabilities. `smooth_*` centres
  over covariate values to remove the intercept. Comparisons with `mu`
  always use the latent mean target, including as a proxy for the other
  families.
* Coverage pools correlated points across samples and categories for
  nominal 95% pointwise intervals conditional on smoothing parameters.
  Centred intervals exclude intercept uncertainty. The small basis
  limits recovery even with known truth. Projecting the true latent
  curves onto the fitted spline space alone gives RMSE 0.088 and 0.077
  at 30 and 70 categories. Repeated simulations and larger bases would
  be needed to evaluate calibration.
* Covariance is measured on log odds relative to the first taxon. A
  Dirichlet model implies trigamma variances on log gamma components
  which can be very large for rare categories. Loading RMSE uses
  orthogonal Procrustes alignment after centring over categories. A
  zero second axis pads the one-factor estimate.

## Reproduction

Run these commands from the repository root with R 4.6.2, mgcv 1.9-5,
the package dependencies and macOS or GNU `/usr/bin/time`. The output
directory holds the raw model objects and profiles. Start with a new
directory for each experiment. Existing worker logs are preserved, so
rerunning the driver in the same directory skips previous attempts.

```sh
bench=$(mktemp -d)
mkdir "$bench/lib"
R CMD INSTALL -l "$bench/lib" .
export R_LIBS="$bench/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
s=tools/benchmark-mln/stage5
out="$bench/results"

# All 20 full 30-category fits. This can take hours.
Rscript --vanilla "$s/run.R" "$out" timed

# Optional completed 70-category cases, including the common SD direction probe input.
Rscript --vanilla "$s/run.R" "$out" timed \
  70-180-multinomial-efs 70-180-dirmult-efs 70-180-mln0-efs \
  70-180-mln1-efs 70-180-mln2-efs 70-180-mln0-bfgs

# Full 30-category EFS profiles plus selected CPU-limited profiles.
Rscript --vanilla "$s/run.R" "$out" profile
MLN_PROFILE_GRADIENTS=3 MLN_CPU_SECONDS=350 \
  Rscript --vanilla "$s/run.R" "$out" profile 70-180-mln0-bfgs \
    70-180-mln1-bfgs 70-180-mln2-bfgs 70-180-dirmult-bfgs
MLN_PROFILE_GRADIENTS=3 MLN_CPU_SECONDS=190 \
  Rscript --vanilla "$s/run.R" "$out" profile 70-180-mln0-qncv

Rscript --vanilla "$s/score.R" "$out"
Rscript --vanilla "$s/collect.R" "$out"
Rscript --vanilla "$s/directions.R" "$out"
Rscript --vanilla "$s/replay.R" "$out"
```

Append individual keys to `timed` or `profile` to replace the defaults.
For example, use `30-105-mln0-efs` for a quick check. Timed runs default
to no CPU limit. Most profiles use 100 CPU seconds per process, including
startup, unless `MLN_CPU_SECONDS` is set. The 30-category EFS profiles
always run to completion. The shell can report a CPU limit signal on an
intentionally truncated profile. Check `status` and `worker_error` in the
summaries. The six incomplete 70-category timing probes are omitted from
the reproduction commands.

For finer attribution, optionally supply a trusted local copy of the
mgcv 1.9-5 source tarball to the following command. This requires an R
build toolchain. The script extracts the solver and adds CPU timers in
a temporary directory. It leaves the installed package unchanged.

```sh
Rscript --vanilla "$s/solver.R" "$out" /path/to/mgcv_1.9-5.tar.gz
```

To build the interactive report with `jsonlite` from the saved summaries
alone, run the command below. Substitute `"$out"` for `"$s/results"` to
view a new run after collecting the profiles and direction comparisons.

```sh
s=tools/benchmark-mln/stage5
Rscript --vanilla "$s/report.R" "$s/results" /tmp/mln-stage5.html
```
