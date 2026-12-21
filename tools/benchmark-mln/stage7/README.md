# Stage 7. OpenMP for integration and factor derivatives

Use `control = mgcv::gam.control(nthreads = 4, ncv.threads = 4)` in
`gam()` to request up to four threads. Each setting defaults to one.
The family uses `nthreads` for ordinary likelihood calculations and
REML derivatives. It uses `ncv.threads` for the extra NCV and QNCV
derivative pass, regeneration of third derivatives and the held-out
NCV likelihood. The neighbourhood deletion solves remain serial.

Workers split independent rows of conditional quadrature and disjoint
slices of the packed factor derivatives. They preserve the order of sums
over quadrature nodes and use private workspaces. Small jobs may stay
serial. See the [mathematical notes](../../../inst/maths/multinomial-logistic-normal.md#parallel-integration)
and [build instructions](../../../README.md#openmp-builds).

## Complete fits

Each [simulated data set](../stage5/community.R) has independent residual
logit variation plus two shared factors. Fit a separate cubic regression
spline per log ratio with a common estimated logit SD. All six
[REML fits](results/fits-comparison.csv) converged with outer BFGS,
30 categories, 105 samples and 29 smoothing parameters.

| Factors | 1 thread (s) | 4 threads (s) | Speedup | Peak MiB, 1 → 4 | Outer iterations |
|---:|---:|---:|---:|---:|---:|
| 0 | 5.655 | 2.383 | 2.37× | 291 → 274 | 20 |
| 1 | 67.897 | 25.829 | 2.63× | 369 → 373 | 21 |
| 2 | 347.523 | 118.748 | 2.93× | 441 → 441 | 27 |

Each cell represents one run. Peak memory includes the entire R process.
The two-factor fit used about the same peak memory with either setting.
All 19 [quantities compared](results/fits-agreement.csv) per model
were bitwise identical, including coefficients, smoothing parameters,
link and mean proportion predictions, gradients and covariance matrices.

## Fixed-coefficient evaluations

Use the stage 5 EFS solutions and reconstruct the penalized system before
timing. For REML, time the likelihood and derivatives including the
traces required for the smoothing gradient. For NCV and QNCV, include
the complete score and gradient for 35 neighbourhoods of three samples,
including the deletion solves. Each row gives medians of three trials
per thread count. The speedup is the ratio of the one- and four-thread
medians. The 70-category cases cover evaluations only.

| Criterion | Categories | Samples | Factors | 1 thread (s) | 2 threads (s) | 4 threads (s) | Speedup |
|:---|---:|---:|---:|---:|---:|---:|---:|
| REML | 30 | 105 | 0 | 0.023 | 0.014 | 0.009 | 2.56× |
| REML | 30 | 105 | 1 | 0.267 | 0.154 | 0.099 | 2.70× |
| REML | 30 | 105 | 2 | 1.262 | 0.721 | 0.451 | 2.80× |
| REML | 70 | 180 | 0 | 0.104 | 0.062 | 0.040 | 2.60× |
| REML | 70 | 180 | 1 | 1.171 | 0.773 | 0.513 | 2.28× |
| REML | 70 | 180 | 2 | 5.609 | 3.501 | 2.482 | 2.26× |
| NCV | 30 | 105 | 2 | 6.708 | 4.597 | 4.053 | 1.66× |
| QNCV | 30 | 105 | 2 | 5.303 | 4.420 | 3.738 | 1.42× |

All 300 [component comparisons](results/agreement.csv) were bitwise
identical. The [summary](results/summary.csv) includes CPU time, peak
resident memory and median paired speedups. The [individual trials](results/evaluations.csv)
separate the first likelihood pass and the neighbourhood calculations.

## Reproduction

The measurements used arm64 macOS, R 4.6.2, mgcv 1.9-5 and Apple Clang
with libomp. The drivers set the default OpenMP and BLAS thread counts
to one. The family explicitly requests its team size for each region.
Each worker is a fresh R process. Elapsed time excludes data generation
and serialization. Peak resident memory from `/usr/bin/time` includes
both. Some runs overlapped with package checks. Treat small differences,
especially at millisecond durations, with caution.

The archived measurements set the limits directly on the fitted family
before the interface moved to `gam.control()`. The full-fit driver now
passes both controls to `gam()`. The fixed-coefficient driver calls the
callbacks directly. It supplies both internal limits and the NCV
callback's `nt` argument. The internal stage number 8 selects the
stage 6c algorithms in both arms of the comparison.

We [repeated the four-thread fits](results/fits-control-comparison.csv)
through `gam.control()` during package checks. They took 2.548, 29.377
and 135.314 seconds, respectively. All 57 comparisons against the
original one-thread fits again matched exactly. Repeating each of the
eight four-thread evaluations with the updated driver also reproduced
the original results bit for bit. These reruns checked the interface.
Concurrent work varied between runs, so the timing differences cannot
be attributed to the change in interface.

Run from the package root on Linux or macOS with an OpenMP build of
inlaws installed. Reuse an existing stage 5 directory with the six
EFS fits in place of the first command that fits models, if available.

```sh
b=$(mktemp -d)
s=tools/benchmark-mln
MLN_STAGE=8 Rscript --vanilla "$s/stage5/run.R" "$b/reference" timed \
  30-105-mln0-efs 30-105-mln1-efs 30-105-mln2-efs \
  70-180-mln0-efs 70-180-mln1-efs 70-180-mln2-efs
Rscript --vanilla "$s/stage7/evaluate.R" "$b/reference" "$b/eval" 3
Rscript --vanilla "$s/stage7/collect.R" "$b/results" "$b/eval"
for i in 1 4; do
  MLN_STAGE=8 MLN_THREADS="$i" Rscript --vanilla "$s/stage5/run.R" \
    "$b/fit-$i" timed 30-105-mln2-bfgs 30-105-mln1-bfgs 30-105-mln0-bfgs
  Rscript --vanilla "$s/stage5/collect.R" "$b/fit-$i"
done
Rscript --vanilla "$s/stage7/compare-fits.R" "$b/fit-1" "$b/fit-4" "$b/results"
Rscript --vanilla "$s/stage7/report.R" "$b/results" "$b/stage7.html"
```

To render the archived report alone, use the following command.

```sh
Rscript --vanilla tools/benchmark-mln/stage7/report.R tools/benchmark-mln/stage7/results stage7.html
```
