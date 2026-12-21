# Stage 8f. Where the main fitting iterations spend time

This study profiles the stage 8e family with four and five factors.
It leaves the implementation, objective and integration rules unchanged.
All four [complete fits](results/fit.csv) used `mgcv::gam()` with
`method = "REML"`, `optimizer = "efs"` and sparse level 5. There are
1,809 factor points per composition at rank four and 4,353 at rank five.

## Complete fits

The [mixed fixtures](../stage8e/fixture.R) have 54 compositions, a
smooth for the first log ratio, and a common log SD to estimate. The
[larger simulations](../stage8d/community.R) have 105 compositions,
30 categories, a smooth on each of 29 log ratios, and independent SD
fixed at zero. Both estimate all free loadings jointly with the means.

| Case | Factors | Categories | Threads | Main | Null | Check | Total |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| mixed4 | 4 | 8 | 2 | 113.6 | 8.6 | 21.7 | 143.9 |
| mixed5 | 5 | 9 | 2 | 337.9 | 32.6 | 206.6 | 577.1 |
| large4 | 4 | 30 | 4 | 139.3 | 6.1 | 2.4 | 147.8 |
| large5 | 5 | 30 | 4 | 432.9 | 15.0 | 21.2 | 469.1 |

Times are elapsed seconds. The main fit includes setup, coefficient
optimisation and smoothing parameter selection. The separate null fit
and the automatic comparison against product quadrature are timed
independently. The integration check can itself be expensive at rank
five, especially with estimated dispersion.

| Case | Grid and shifts | Conditional | Factor moments | Projection (s) | All likelihood calls |
| :--- | ---: | ---: | ---: | ---: | ---: |
| mixed4 | 1.7% | 95.9% | 2.0% | 0.002 | 99.9% |
| mixed5 | 1.3% | 95.6% | 2.7% | 0.003 | 100.0% |
| large4 | 8.1% | 38.4% | 50.0% | 0.257 | 98.8% |
| large5 | 8.6% | 37.4% | 51.5% | 0.403 | 99.4% |

Percentage columns use the **main fit** as denominator. The conditional calculation
includes the independent-logit quadrature where applicable. Otherwise it
evaluates a multinomial at each shifted logit vector. Factor moments
combine the conditional scores and Hessians across factor points,
including derivatives with respect to the loadings. Projection maps the
marginal predictor derivatives to the coefficient scale.

Independent-logit quadrature alone took 94.8% and 94.7% of main fitting
time in the mixed cases. In the 30-category fits without independent
dispersion, the log-factorial calls inside the conditional calculation
took 11.9% and 14.5% of the main fit. They recompute the same counting
constant across factor nodes.

| Case | EFS iterations | Solves | Calls | Hessians | Median Hessian (s) | First solve / main | Exact repeats |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| mixed4 | 3 | 4 | 38 | 38 | 2.91 | 54.0% | 3 |
| mixed5 | 4 | 6 | 43 | 43 | 7.86 | 44.2% | 6 |
| large4 | 9 | 10 | 88 | 88 | 1.44 | 62.0% | 9 |
| large5 | 8 | 9 | 117 | 117 | 3.72 | 63.0% | 8 |

The [call records](results/calls.csv) use solve 0 for the initial
smoothing parameter calculation. Solve 1 is the first coefficient
optimisation in `gam.fit5`. Further coefficient solves can include
trials within an EFS update. Their counts differ from the reported
outer iteration counts. `deriv = 1` requests a value, score and Hessian
in these fits. The collector checks solve boundaries against mgcv's
trace.

The first coefficient solve accounts for 44–63% of the main fit.
Across all four fits, every one of the 286 likelihood calls requested
a Hessian. The 26 calls at exactly repeated predictors accounted for
7.2–14.1% of main fitting time by case.

The `prior` column gives the last earlier Hessian call with exactly
the same predictor values or zero if none matched. Reuse would also
require unchanged counts, weights, integration rule and parameter
mapping. The design can change between solves. The recorded time of
matching calls is an upper bound on the savings from exact reuse.
No cache was enabled.

## Matched evaluations at 30 and 70 categories

The full fits differ in more than dispersion. To isolate that choice,
the [fixed evaluations](probe.R) hold the counts, means, loading
matrix, anchors, grid and two threads constant. They use the smallest
and largest totals from the [same simulation](inputs.R) for each size
and rank. Evaluate either the multinomial conditional model or a model
with a common log SD evaluated at log(0.32).

| Independent SD | Categories | Factors | Value | Score | Hessian | Allocated MiB |
| :--- | ---: | ---: | ---: | ---: | ---: | ---: |
| Zero | 30 | 4 | 0.009 | 0.011 | 0.028 | 34.7 |
| Zero | 70 | 4 | 0.019 | 0.025 | 0.123 | 118.9 |
| Zero | 30 | 5 | 0.021 | 0.026 | 0.080 | 85.4 |
| Zero | 70 | 5 | 0.048 | 0.060 | 0.399 | 303.9 |
| Estimated | 30 | 4 | 0.340 | 0.348 | 0.390 | 27.7 |
| Estimated | 70 | 4 | 0.755 | 0.775 | 0.943 | 111.2 |
| Estimated | 30 | 5 | 0.811 | 0.833 | 0.948 | 68.3 |
| Estimated | 70 | 5 | 1.807 | 1.861 | 2.346 | 266.1 |

Each time is the median of three calls in seconds for **two rows**.
Score includes the value. Hessian includes both lower orders. These
are marginal predictor derivatives before coefficient projection.
The last column sums allocations above 4 KiB recorded by `Rprofmem`
in a separate Hessian evaluation. This measures cumulative allocation
and can exceed the memory in use at any one time. See the [raw trials](results/probes.csv)
for each component and the largest individual allocation.

With 70 categories and five factors, the value alone took 77% of
the full evaluation time with a common SD, and 12% with zero SD.
In the latter case the median time increased from 0.060 to 0.399 s
when the Hessian was requested. Differences across orders also
include changes in batching and the associated allocations.

## Native samples

For five factors and 30 categories, [native.R](native.R) repeatedly
evaluates the same two-row Hessian on one thread. The macOS sampler
records the process for eight seconds per model at a 1 ms interval.
In the [estimated-SD run](results/mixed-native.csv), 34.9% of samples
were in `exp` and 23.6% in `log1p`, including linker stubs.
The inner quadrature routine itself took another 28.7% of leaf samples.
In the [zero-SD sample](results/zero-native.csv), `factor_hessian`
accounted for 66.7% and R garbage collection for 10.7%.
These are fractions of sampled stacks on one thread. Use the complete
fit timings above for end-to-end attribution with OpenMP.

## Priorities for the next experiments

1. **Estimated SD.** Profile changes to the weight calculation in
   [inner()](../../../src/mln_quadrature.c#L65). At 15 points per inner
   and outer integral the five-factor, nine-category fit visits
   476 million innermost points per full evaluation before accounting
   for mode finding. One option is to multiply the positive Jacobian
   into rescaled weights, saving one `log1p` per point. Compare log
   masses, scores and Hessians with the original implementation,
   including the large-count path, tails and signed sparse sums.
2. **Zero independent SD.** Target the [factor Hessian loop](../../../src/mln_factor.c#L131)
   and the repeated [multinomial calculations](../../../R/multinomial-numerics.R#L78).
   The five-factor, 30-category Hessian combines 6.18 billion
   predictor-pair and factor-point contributions per full evaluation.
   Test reducing temporary allocations and computing the multinomial
   counting constant once per composition. Preserve the existing
   stable calculation for large totals.
3. **Initial coefficients.** A cheaper pilot for the first solve could
   benefit both cases. This requires checking convergence to the same
   solution, including smoothing parameters and loading covariances.
   Exact reuse between solves has a smaller potential benefit here.

## Measurement and validation

[Private copies](timers.R) add elapsed-time wrappers only to the
likelihood path. `grid` includes the conditional evaluations used in
mode finding. `points` transforms the rule and `shift` constructs
shifted logits. The `conditional` time contains `quadrature`,
`probability`, `lgamma`, `packed` and `conditional_other`.
The last four are the probability calculation, log-factorial calls,
packed multinomial derivatives and remaining conditional work.
The `moments` and `project` clocks are separate. `other` is the
remaining time inside the likelihood callback. Small timings include
timer overhead, lazy argument evaluation and any intervening garbage
collection.

The four profiles reproduced every reference coefficient, smoothing
parameter and fitted deviance. The larger controls were saved by the
[stage 8d runs](../stage8d/large.R). The four-factor mixed control came
from [stage 8e](../stage8e/whole.R). For the five-factor mixed control,
[reference.R](reference.R) used the original likelihood throughout and
skipped only the two post-fit calculations. The [collector](collect.R)
also checks the estimated SDs and number of EFS iterations against the
archived stage 8d results.

All 72 timed evaluations at fixed parameters were bitwise identical to
the uninstrumented calls at the same derivative order. The scripts also
check agreement of lower derivatives across orders. All results are
for synthetic data. These timings do not establish loading recovery or
integration accuracy for a new data set.

The macOS resource monitor could not collect peak resident memory
for the five-factor fits. R recorded the elapsed times and results
before the external utility failed. The complete-fit table reports
only the timings measured inside R.

## Reproduction

Run from the package root with the stage 8e code installed, R built
with memory profiling, and the same BLAS settings for all runs. The
measurements used R 4.6.2, mgcv 1.9-5, Apple silicon and OpenMP.
Each complete profile is one run. Some runs overlapped. Compare shares
within each fit and avoid interpreting wall-time differences from
earlier stages as changes in performance. The fit logs contain the
mgcv trace used for validation.

```sh
b=tools/benchmark-mln
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for s in mixed4 mixed5 large4 large5; do
  Rscript --vanilla "$b/stage8f/fit.R" "$s" "$out/$s" > "$out/$s.log" 2>&1
done
Rscript --vanilla "$b/stage8f/probe.R" "$out"

# Reuse saved reference fits if available, or regenerate them here.
for r in 4 5; do
  Rscript --vanilla "$b/stage8d/large.R" "$r" 5 4 "$out/large-$r.rds"
done
Rscript --vanilla "$b/stage8e/whole.R" "$b/stage8e" 4 "$out/control4"
Rscript --vanilla "$b/stage8f/reference.R" "$out/control5.rds"
Rscript --vanilla "$b/stage8f/collect.R" "$out" "$out/results"

# Optional single-thread sampling on macOS
for s in mixed zero; do
  Rscript --vanilla "$b/stage8f/native.R" "$s" "$out/results/$s-native.csv"
done
```
