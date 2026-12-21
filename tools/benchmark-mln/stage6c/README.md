# Stage 6c · Direct REML traces

For `multinomial_logistic_normal()` fitted by REML with outer BFGS,
the smoothing gradient uses one trace per log smoothing parameter.
[Stage 6b](../stage6b/README.md) calculated and stored a packed array
of third derivatives before taking those traces. Stage 6c integrates
the required combinations directly. For a row with P predictors,
the third derivative result now contains P values instead of
P(P + 1)(P + 2)/6. The symmetric matrix used in the contraction and
the predictor Hessian still take quadratic storage. See the
[derivation](../../../inst/maths/multinomial-logistic-normal.md#direct-reml-traces).

## Complete fits

The synthetic assemblages have 105 samples, 30 categories, a common
residual logit SD, 29 independent smooths and about 24% zero counts.
All six `gam()` calls converged. Each pair used the same number of
outer iterations and coefficient fits.

| Residual factors | Iterations | 6b CPU s | 6c CPU s | Speed-up | 6b peak MiB | 6c peak MiB |
|---:|---:|---:|---:|---:|---:|---:|
| 0 | 20 | 5.94 | 5.72 | 1.04× | 300 | 275 |
| 1 | 21 | 78.47 | 68.15 | 1.15× | 523 | 391 |
| 2 | 27 | 411.90 | 343.95 | 1.20× | 663 | 444 |

With two factors, CPU time fell by 16.5% and peak resident memory by
33.1%. Complete fits also spend time estimating coefficients, computing
lower derivatives, checking integration accuracy and fitting the null
model. Only the REML trace calculations use the new algorithm. Each
[complete fit](results/fits-comparison.csv) ran once. Small timing
differences, especially for rank zero, may reflect machine load.

The largest absolute differences between [converged fits](results/fits-agreement.csv)
were 1.00e-14 in predicted mean proportions, 1.73e-13 in coefficients
and 5.38e-10 in log smoothing parameters. The largest
absolute change on the original smoothing parameter scale, 0.00712,
was for a value of about 24.1 million in the one-factor fit.
The maximum relative smoothing parameter change was 5.39e-10 or less.

## Matched gradient evaluations

Each evaluation calls the family likelihood at the same saved EFS
coefficients with the same inverse penalized Hessian and smoothing
directions. It includes the score, Hessian and all traces. This isolates
the gradient calculation from changes in optimiser paths. The 70-category
data have 180 samples, 69 independent smooths and about 42% zeros.
Only individual evaluations were measured at this size.

| Categories | Factors | 6b CPU s | 6c CPU s | Speed-up | 6b peak MiB | 6c peak MiB | R allocations saved |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 30 | 0 | 0.027 | 0.024 | 1.13× | 200 | 199 | 64.2% |
| 30 | 1 | 0.492 | 0.264 | 1.86× | 306 | 245 | 63.8% |
| 30 | 2 | 2.421 | 1.244 | 1.95× | 402 | 277 | 74.6% |
| 70 | 0 | 0.218 | 0.104 | 2.10× | 304 | 222 | 81.7% |
| 70 | 1 | 3.813 | 1.167 | 3.27× | 528 | 371 | 83.1% |
| 70 | 2 | 23.537 | 5.713 | 4.12× | 610 | 454 | 79.7% |

The [summary](results/summary.csv) reports medians of three
[paired runs](results/evaluations.csv) and the ratio of median CPU times.
Across all 18 pairs the likelihood, row log masses, coefficient score
and Hessian [agreed exactly](results/agreement.csv). The largest
absolute difference in the traces was 2.78e-15. Small changes in
summation order can still affect other optimisation paths. The
comparisons test implementation agreement at the same quadrature order.
They do not measure error relative to exact integration.

Separate [allocation measurements](results/allocations.csv) use
`Rprofmem()`. For 70 categories and two factors the cumulative allocation
fell from 11,144 to 2,257 MiB. These totals count successive allocations,
including storage reused by R. They exclude page events and allocations
outside R. Peak resident memory measures the whole process, including
loading the fit, reconstructing the penalized system and saving results.

The [CPU profiles](results/profiles.csv) were collected alongside
allocation measurements with 5 ms sampling. At 70 categories with two
factors the share of samples in the factor moments kernel fell from
55.3% to 8.8%. Quadrature over the independent logits and auxiliary log
rate now accounts for 62.8%. Sampling and profiling overhead limit the
precision of these shares, especially in the shortest runs.

## What carries over to NCV and QNCV

For each of the first and last three-sample neighbourhoods, the
[feasibility check](neighbourhoods.R) uses the deletion shift u and
every smoothing direction v on the predictor scale. It checks the
QNCV product T[.,u,u] and all the mixed products T[.,u,v] needed for
deletion derivatives. The packed reference recovers mixed products
by polarization. The direct calculation integrates once with uu' and
once per direction with (uv' + vu')/2. All [products](results/neighbourhoods.csv)
agreed within 4.72e-15.

At 70 categories, integrating separately for 69 directions and the
quadratic term took 13.26 CPU seconds for six rows. Building a single
packed tensor and checking those products took 2.75 seconds. At 30
categories the corresponding times were 2.15 and 0.18 seconds. These
are single measurements of row products. The production deletion code
batches directions and may reuse derivatives from the first pass.

NCV and QNCV retain the stage 6b implementation. A direct replacement
would need to share the conditional moments across directions, handle
overlapping neighbourhoods and supply the full coefficient Hessian
derivative for each smoothing parameter in the first pass. The REML
algorithm only needs one common matrix per row. EFS is unchanged.

## Reproduction

Run from the package root with the current checkout installed in
`R_LIBS`. These measurements used arm64 macOS, R 4.6.2 and mgcv 1.9-5.
Each timed worker used one thread. Some processes ran concurrently.
CPU time combines user and system time. The drivers use the peak
resident size from macOS `time -l` or GNU `time -v`. The internal
`inlaws.mln.stage` settings 7 and 8 select the packed and direct paths.
The family defaults to setting 8.

```sh
s=tools/benchmark-mln/stage6c
f=tools/benchmark-mln/stage5
bench=$(mktemp -d)
ref="$bench/efs"
out="$bench/results"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla "$f/run.R" "$ref" timed \
  30-105-mln0-efs 30-105-mln1-efs 30-105-mln2-efs \
  70-180-mln0-efs 70-180-mln1-efs 70-180-mln2-efs
for stage in 7 8; do
  MLN_STAGE="$stage" Rscript --vanilla "$f/run.R" "$bench/$stage" timed \
    30-105-mln0-bfgs 30-105-mln1-bfgs 30-105-mln2-bfgs
  Rscript --vanilla "$f/collect.R" "$bench/$stage"
done
Rscript --vanilla "$s/compare-fits.R" "$bench/7" "$bench/8"
Rscript --vanilla "$s/evaluate.R" "$ref" "$bench/evaluations" 3
Rscript --vanilla "$s/collect.R" "$out" "$bench/evaluations"
Rscript --vanilla "$s/profile.R" "$ref" "$bench/profiles"
Rscript --vanilla "$s/neighbourhoods.R" "$ref" "$out"
cp "$bench/8"/fits-*.csv "$bench/profiles"/*.csv "$out/"
Rscript --vanilla "$s/report.R" "$out" "$bench/summary.html"
```

To render the interactive report without fitting models, use
`Rscript --vanilla tools/benchmark-mln/stage6c/report.R tools/benchmark-mln/stage6c/results summary.html`.
The report requires `jsonlite`.
