# Stage 6b · Reusing derivatives in NCV and QNCV

[Stage 6a](../stage6a/README.md) sped up neighbourhood deletion for
`multinomial_logistic_normal()`. The remaining work included computing
third derivatives twice when the packed array exceeded the block size.
Stage 6b changes how the two passes share those derivatives. It keeps
the likelihood, adaptive quadrature, log smoothing parameter gradients,
summation order and optimiser.

## Complete fits

These synthetic data have 30 categories, 105 samples, an independent
smooth for each of the 29 mean log ratios, one common residual logit SD
and two residual factors. Each neighbourhood deletes three complete
count vectors. At 30 categories only the two-factor model requires
multiple blocks with the default settings.

| Method | Stage 6a CPU min | Stage 6b CPU min | Speed-up | Stage 6a peak MiB | Stage 6b peak MiB |
|---|---:|---:|---:|---:|---:|
| NCV | 22.66 | 18.86 | 1.20× | 668 | 850 |
| QNCV | 20.73 | 16.99 | 1.22× | 688 | 792 |

The default cut CPU time by 16.8% for NCV and 18.1% for QNCV.
Peak resident memory rose by 27.3% and 15.1%, respectively. Retaining
derivatives saves repeated integration but keeps more data live. R can
also change when it collects garbage. The cache budget alone does not
predict the change in the high-water mark. Use `ncv_cache = 0` to avoid
retaining blocks when memory is tight.

Both fits converged after the same 67 and 68 outer iterations as stage
6a. All 14 [fitted quantities](results/fits-agreement.csv) agreed
exactly in each case, including all 29 smoothing parameters, coefficients,
expected compositions, held-out links and derivatives, and the covariance
estimates `Vp`, `Vc` and `Vg`.

The [complete fit timings](results/fits-comparison.csv) compare the
original stage 6a runs on this machine with one fresh run per criterion
for stage 6b. CPU seconds are user plus system time for `gam()` including
initialisation and post-processing. Peak resident memory covers the
whole worker including setup and saving the fit. All workers used one
thread on arm64 macOS with R 4.6.2 and mgcv 1.9-5. Jobs sometimes ran
concurrently. Wall time and single-run differences are sensitive to load.

## One score and gradient

Each comparison uses the [same EFS fits](../stage5/README.md) and
identical penalised systems for both versions, with 29 or 69 smoothing
directions. Every evaluation uses **all** neighbourhoods. Cells show
**CPU seconds / peak resident MiB**. The first four rows give medians
over three fresh workers per version with alternating run order. The
last two rows are single pairs. No 70-category NCV or QNCV model was
run to convergence for this comparison.

| Categories | Factors | Method | Stage 6a | Stage 6b | Rows reused |
|---:|---:|---|---:|---:|---:|
| 30 | 2 | NCV | 8.04 / 508 | 7.75 / 531 | 72 of 105 |
| 30 | 2 | QNCV | 7.14 / 510 | 5.60 / 531 | 72 of 105 |
| 70 | 0 | NCV | 8.22 / 492 | 8.46 / 442 | 0 of 180 |
| 70 | 0 | QNCV | 7.89 / 486 | 8.07 / 461 | 0 of 180 |
| 70 | 1 | QNCV | 28.67 / 956 | 29.61 / 846 | 18 of 180 |
| 70 | 2 | QNCV | 120.23 / 1080 | 115.56 / 925 | 5 of 180 |

The [raw measurements](results/evaluations.csv) separate the time
building coefficient derivatives from the neighbourhood callback. The
[summary](results/summary.csv) reports both the ratio of medians and
the median of paired ratios. At 30 categories the median paired
speed-ups were 1.19× and 1.26× for NCV and QNCV. At 70 categories the
default mainly reduced peak resident memory, by 5–14%. The measured
CPU changes there were within 4% in either direction.

All 14 default comparisons and both larger-cache comparisons agreed
exactly with stage 6a on all ten [checked components](results/agreement.csv).
These include the criterion, gradient, held-out links and derivatives,
gradient cross-products, row log masses, total log likelihood, coefficient
score, Hessian and Hessian derivatives. The comparison rejects non-finite
differences or errors of 1e-7 or more after scaling by one plus the
absolute reference value. Exact agreement describes the runs on this
machine.

## Choosing a memory budget

`ncv_block_size` controls the number of rows processed together.
`ncv_cache` sets a separate budget in MiB for retaining initial blocks
of third derivatives and, for factor models, adaptive grids. It is
local to a single likelihood evaluation. No files are written during
fitting. By default the family retains up to one initial factor block
within 64 MiB. Without factors the default retains none. Set
`ncv_cache = 0` to disable reuse while keeping the Hessian accumulator.
When the entire dataset fits in one block no extra cache is needed.

At 70 categories with two factors the first pass has 36 five-row blocks.
The second pass has 60 neighbourhoods of three. A larger budget allows
more reuse. These are single full QNCV gradient evaluations at the
same fitted parameters.

| Factors | Cache | Rows reused | CPU seconds | Peak MiB |
|---:|---|---:|---:|---:|
| 1 | Default | 18 | 29.61 | 846 |
| 1 | 640 MiB | 180 | 28.72 | 1284 |
| 2 | Default | 5 | 115.56 | 925 |
| 2 | 640 MiB | 49 | 91.70 | 2073 |

The 640 MiB setting saved about 21% of CPU time in the two-factor
case while more than doubling peak resident memory. For one factor,
it saved about 3%. The budget only counts the retained numerical arrays.
The active block, quadrature workspaces, model matrices, derivative
matrices and garbage collection also affect peak memory.

### Why some rows are regenerated

A whole block can be reused directly if its rows and order match.
Otherwise, with factors, recompute the grid for the requested rows.
Within this grid, reuse each conditional batch only when its rows,
order, nodes and log weights are identical. The batch boundaries
matter because the integrator shares convergence tests across rows.

At 30 categories the first pass splits 105 rows into groups of 73 and
32. The second pass needs 72 and 33. At the EFS solution the first 72
rows matched exactly. Reusing the remaining derivatives without checking
the new grouping would have changed some entries by up to 8.53e-14.
Small changes in the gradient can affect BFGS line searches. The cache
checks leave the original grouping and summation order intact.

In separate [30-category QNCV profiles](results/replay.csv), the
share of CPU samples spent obtaining the third derivatives in the
neighbourhood callback fell from 30.5% to 15.1%. This includes checking
and retrieving cached derivatives. The stage 6a figure of 31.7% was
from its earlier profile. The deletion solver now accounts for 43.4%
of samples. The profile uses a 5 ms nominal CPU sampling interval. With
blocking disabled the maximum difference in the criterion, gradient,
held-out links and their derivatives versus blocked evaluation was
9.10e-13 in both versions.

## Allocation volume

A single set of 69 dense Hessian derivatives for the two-factor
70-category model occupies 90.2 MiB. Previously each block produced
another set and adding it to the running total produced a further copy.
Stage 6b accumulates these matrices in private R-managed storage.
When predictor columns overlap, it uses an extra reusable set to
preserve the within-block summation order. See the [numerical notes](../../../inst/maths/multinomial-logistic-normal.md).

[Separate allocation profiles](results/allocations.csv) used `Rprofmem()`
on both passes of each full QNCV evaluation. These are cumulative MiB
allocated through R. A byte can be allocated, released and allocated
again during the same evaluation. Totals exclude page events, allocations
outside R and construction of the initial penalised system. All ten
checked components matched exactly in each comparison.

| Categories | Factors | Stage 6a MiB | Stage 6b MiB | Change |
|---:|---:|---:|---:|---:|
| 30 | 2 | 1018 | 747 | −26.6% |
| 70 | 0 | 418 | 337 | −19.3% |
| 70 | 1 | 7159 | 5742 | −19.8% |
| 70 | 2 | 29068 | 22557 | −22.4% |

## Reproduction

Render the archived results from the package root with `jsonlite` installed.

```sh
s=tools/benchmark-mln/stage6b
Rscript --vanilla "$s/report.R" "$s/results" /tmp/mln-stage6b.html
```

To repeat the experiments use macOS or Linux with GNU time, an R build
supporting memory profiling and several GiB of temporary space. These
commands can take hours. The benchmark setting `inlaws.mln.stage`
selects 6 for the stage 6a reference and 7 for the current default.

```sh
bench=$(mktemp -d)
mkdir "$bench/lib"
R CMD INSTALL --clean -l "$bench/lib" .
export R_LIBS="$bench/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
s5=tools/benchmark-mln/stage5
s6=tools/benchmark-mln/stage6a
s=tools/benchmark-mln/stage6b
ref="$bench/efs"

# Or point ref at existing stage 5 models.
Rscript --vanilla "$s5/run.R" "$ref" timed 30-105-mln2-efs \
  70-180-mln0-efs 70-180-mln1-efs 70-180-mln2-efs

# The original stage 6a timed fits and fits.csv can be reused for 6.
for stage in 6 7; do
  out="$bench/reference"
  if [ "$stage" = 7 ]; then out="$bench/fits"; fi
  MLN_STAGE=$stage Rscript --vanilla "$s5/run.R" "$out" timed \
    30-105-mln2-ncv 30-105-mln2-qncv
  Rscript --vanilla "$s5/collect.R" "$out"
  mkdir -p "$bench/profile/$stage"
  cp "$ref/30-105-mln2-efs-timed.rds" "$bench/profile/$stage/"
  MLN_STAGE=$stage Rscript --vanilla "$s5/replay.R" "$bench/profile/$stage"
done
Rscript --vanilla "$s6/compare-fits.R" "$bench/reference" "$bench/fits" stage6b

Rscript --vanilla "$s/evaluate.R" "$ref" "$bench/eval" 3 30 \
  70-180-mln0-ncv 70-180-mln0-qncv
Rscript --vanilla "$s/evaluate.R" "$ref" "$bench/full" 1 \
  70-180-mln1-qncv 70-180-mln2-qncv --full
Rscript --vanilla "$s/collect.R" "$bench/default" "$bench/eval" "$bench/full"
MLN_CACHE_MIB=640 Rscript --vanilla "$s/evaluate.R" "$ref" "$bench/large" 1 \
  70-180-mln1-qncv 70-180-mln2-qncv --stage=7 --full
Rscript --vanilla "$s/collect.R" "$bench/out-large" \
  --reference="$bench/full" "$bench/large"
Rscript --vanilla "$s/allocations.R" "$ref" "$bench/allocations"
Rscript --vanilla "$s/summarise.R" "$bench" "$bench/results"
Rscript --vanilla "$s/report.R" "$bench/results" "$bench/summary.html"
```

The timing driver preserves completed pairs of model summaries and logs.
Use a fresh directory when changing the cache budget. Omitting `--full`
for either large factor case requests just the first and last neighbourhoods.
The archived results use all neighbourhoods.
