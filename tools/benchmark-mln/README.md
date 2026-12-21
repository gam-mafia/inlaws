# Multinomial logistic-normal fitting benchmarks

The two complete fits took 2.66 and 3.57 times as long in R as with the
new defaults. For 105 samples and 70 categories, peak resident memory for
a two-factor QNCV score and gradient fell from 3,704 to 577 MiB. The
largest absolute difference across the six benchmarks was below 1.98e-10.

[Stage 5](stage5/README.md) profiles separate smooths for every log ratio
at 30 and 70 categories. It includes predictive scores and recovery
checks under known two-factor variation. [Stage 6a](stage6a/README.md)
compares the new C deletion gradients with mgcv at matched parameters
and through independent NCV and QNCV fits. [Stage 6b](stage6b/README.md)
measures reuse of third derivatives and accumulation of the coefficient
Hessian derivatives across blocks. [Stage 6c](stage6c/README.md)
compares packed and directly contracted third derivatives in REML
gradients and complete fits with outer BFGS. [Stage 7](stage7/README.md)
measures OpenMP scaling for quadrature and factor calculations.
[Stage 8a](stage8a/README.md) checks the three-factor reference model,
quadrature sensitivity and memory use with large product grids.
[Stage 8b](stage8b/README.md) compares adaptive sparse grids, fixed
Sobol points and Laplace with that reference, including complete REML
fits and a population check of covariance estimation.
[Stage 8c](stage8c/README.md) checks the package's nested sparse grid
with REML, NCV and QNCV, including signed integration in batches.
[Stage 8d](stage8d/README.md) examines four and five factors, smoothing
selection, predictive accuracy and integration error.
[Stage 8e](stage8e/README.md) compares null fits, complete EFS timings
and numerical agreement after refining the intercept-only model.
[Stage 8f](stage8f/README.md) profiles EFS iterations at four and five
factors and separates the costs of likelihood, score and Hessian
calculations at 30 and 70 categories.
[Stage 8g](stage8g/README.md) reduces the cost of quadrature over
independent logit variation. [Stage 8h](stage8h/README.md) measures
time and allocations for blocked multinomial derivatives with zero
independent SDs. [Stage 8i](stage8i/README.md) compares EFS starts on
the full and reduced grids, including sensitivity to loading signs.

## Results

Each cell gives **elapsed seconds / peak resident MiB**. Each stage
includes all preceding stages. The first stage 4 column forces nine rows
so that even the small fits exercise blocking. The final column uses the
family default.

| Case | R | 1 | 2 | 3 | 4 with 9 rows | 4 default |
| --- | ---: | ---: | ---: | ---: | ---: | ---: |
| Five-category QNCV fit | 64.09 / 427 | 27.33 / 359 | 25.89 / 298 | 24.54 / 289 | 24.79 / 293 | 24.09 / 290 |
| 30-category NCV fit | 6.51 / 689 | 6.59 / 681 | 3.44 / 555 | 2.08 / 413 | 1.81 / 322 | 1.83 / 430 |
| 70-category likelihood, gradient and Hessian | 9.89 / 558 | 4.15 / 378 | 2.95 / 331 | 2.82 / 294 | 2.67 / 306 | 2.88 / 296 |
| 30-category QNCV evaluation | 11.97 / 879 | 10.39 / 688 | 6.87 / 488 | 2.94 / 384 | 4.76 / 297 | 5.10 / 434 |
| 70-category QNCV evaluation | 115.96 / 3704 | 110.40 / 3448 | 86.06 / 2074 | 27.56 / 2010 | 30.76 / 658 | 29.94 / 577 |
| 30-category NCV evaluation | 17.19 / 886 | 11.02 / 671 | 6.22 / 477 | 5.87 / 406 | 9.65 / 279 | 6.58 / 439 |

1. Integrate over the independent logit errors in C.
2. Integrate over the auxiliary log rate and accumulate log-likelihood
   derivatives and factor moments in C. For `sigma = 0`, use the exact
   multinomial likelihood with compiled second and third derivatives.
3. Accumulate coefficient derivatives and contract QNCV changes with the
   packed Hessian and third partials in C.
4. Process third derivatives in blocks. With NCV and QNCV gradients, make a
   second pass over batches of whole neighbourhoods. REML with BFGS only
   needs the first pass. EFS avoids the third partials.

For the 70-category QNCV evaluation, stage 3 took 27.56 seconds at
2,010 MiB. Blocking at the default five rows took 29.94 seconds at
577 MiB. The packed third-partial array alone would occupy 1,201 MiB
for all rows and 57.2 MiB for five. The target of 64 MiB applies to this
array. Each batch must also fit at least one full neighbourhood.

For 30 categories with two factors the automatic target is 73 rows.
Here the default used slightly more peak process memory than stage 3,
despite the smaller array. R can retain memory from earlier allocations.
Use `ncv_block_size = Inf` to avoid recomputation when memory is ample.
Try smaller blocks when peak memory matters. The default processes each complete
fit in a single block. The Hessian case never needs third
derivatives. The first stage has no effect on a pure factor fit with
`sigma = 0`. Differences between identical paths indicate run variability.

## Workloads and agreement

All data are synthetic. Timings for complete fits include smoothing
selection and the null comparison. Both fits reached full convergence.

* `fit` uses QNCV, 72 samples, five categories, a mean smooth, a linear
  term, two factors, a common estimated SD and two zero weights. There
  are 11 quadrature nodes for each log-rate integral and seven per factor.
* `sparse` uses NCV, 105 samples, 30 categories, a mean smooth, one
  factor and zero independent dispersion. It has 16.2% zero counts and
  deletes consecutive groups of three samples, scoring them in reverse
  order within each group.
* `medium` and `large` evaluate a QNCV score and smoothing gradient for
  105 samples with 30 and 70 categories (17.7% and 34.3% zero counts).
  `ncv` uses ordinary NCV on the same 30-category data. All use two
  factors, a common SD, 15 nodes per log-rate rule, seven per factor,
  and three-row neighbourhoods. Each evaluates the likelihood and
  derivatives at specified coefficients, with one smoothing direction
  and a diagonal ridge of 500 to condition the deletion solves away
  from an optimum. These timings cover one evaluation. Fitting many
  smooths requires more directions and repeated evaluations.
* `hessian` uses the 70-category data and stops after the log likelihood,
  coefficient score and Hessian.

[Measurements](measurements.csv) include the stage 0 reference for each
case. [Component comparisons](agreement.csv) report the maximum absolute
difference and the maximum of `abs(x - ref) / (1 + abs(ref))` across
entries. The full fits agreed to within 1.80e-10 for coefficients and
2.58e-11 for smoothing parameters. The fixed-coefficient comparisons
agreed to within 5.46e-12 for the CV scores and 2.78e-15 for their
directional derivatives. Changes in summation order and in the stopping
point of adaptive quadrature can affect last digits. These comparisons
test agreement at matched quadrature orders. Increase the orders to
assess integration error for a given application.

## Additional weighted fit check

Separately, I repeated the weighted four-category example from
`inst/tinytest/test-multinomial-logistic-normal-factor.R` with 75 samples,
one factor, `sigma` fixed at 0 or 0.2 and `ncv_block_size = 8`. All five
stages converged for REML with BFGS, REML with EFS, NCV and QNCV.
The largest absolute difference from R was 8.46e-8 or less, in the NCV
criterion with zero independent SD. For that fit at stage 4, coefficients
differed by at most 7.15e-9, response probabilities by 5.80e-10 and the
smoothing parameter by 3.34e-16. These additional fits are outside the
timed suite.

## Reproducing the comparison

Run from the root of an installed source checkout on macOS or Linux
with GNU time. For a private installation and a single case, use

```sh
bench=$(mktemp -d)
mkdir "$bench/lib"
R CMD INSTALL -l "$bench/lib" .
R_LIBS="$bench/lib" Rscript --vanilla tools/benchmark-mln/run.R "$bench/results" sparse
```

Omit `sparse` to run all six cases, or supply a list of case names. The
full suite needs several GiB for the R reference. The driver fixes the
BLAS and OpenMP thread limits to one and starts a fresh R process for
each case and stage. Its internal `inlaws.mln.stage` option selects
the retained R path (0) or the cumulative native stages (1 to 4) for
this original benchmark. See stages 6a, 6b and 6c for settings 5 to 8.
It saves the R results, logs, summary and per-component errors, and
fails if the maximum scaled discrepancy exceeds 1e-7. The default
benchmark requests nine rows. Use `MLN_BLOCK_ROWS=auto` to measure
the family default, or supply another positive integer.

These measurements used arm64 macOS, R 4.6.2 and mgcv 1.9-5. Elapsed
time covers the timed computation after data generation and family
setup. Peak resident memory is the high-water mark from
`/usr/bin/time -l` for the process, including startup, setup and
serialization. Each cell represents one run. Some runs overlapped with
package validation. Small timing and memory differences should be
interpreted cautiously. The original R installation supplied the
baseline for `fit`, `hessian`, `medium` and `large`. The other cases
used the retained R implementation in the compiled package.
