# Stage 8b. Comparing adaptive integration rules

**Take the nested sparse grid forward for validation.** At rank three, its
297-point rule was the best compromise here between cost, likelihood
accuracy and derivative accuracy. The 343-point product rule remains the
package default and reference for the 30-category model. These experiments
are confined to development scripts, excluded from the package build.
The installed family still supports up to three residual factors.

## What changes in the integral

All methods use the [stage 8a](../stage8a/README.md) conditional
joint count mass, including its counting constant. For each sample,
let $m$ be the posterior mode of its standard normal factor vector and
$R^T R$ the negative Hessian there. Given standard Gaussian points
$z_j$ with weights $w_j$, the [adapter](integrate.R) sets
$u_j = m + R^{-1} z_j$ and integrates by

$$
\widehat P(y) = \sum_j w_j P(y\mid u_j)
\exp\{(\|z_j\|^2 - \|u_j\|^2)/2\}/|\det R|.
$$

The reference nodes are fixed throughout optimisation. The transform
changes with the predictors and the counts. The one-point rule at
the origin gives the Laplace approximation to the **factor integral**.
The inner independent-logit integration is unchanged. For background on
the adaptive transform see [Liu and Pierce (1994)](https://doi.org/10.1093/biomet/81.3.624).

* [Sparse grids](sparse.R) use the Smolyak combination of univariate
  rules with level sum at most L in the hierarchical difference form.
  The first sequence uses orders 1, 3, 5, 7 and so on. The nested
  sequence uses 1, 3 and 9 points, repeating the last order. The
  9-point extension preserves the 3-point nodes and integrates through
  degree 15. At level twice the rank this sequence reaches the full
  9-point product and cannot refine further. See
  [Heiss and Winschel](https://www.sciencedirect.com/science/article/pii/S0304407607002552)
  on sparse likelihood integration and [Genz and Keister](https://doi.org/10.1016/0377-0427%2895%2900232-4)
  on nested Gaussian rules.
* Both sparse sequences can produce negative weights. We merge shared
  nodes, sum absolute contributions on the log scale, then restore
  their signs. The reported cancellation ratio is the sum of absolute
  contributions divided by the signed mass. The adapter stops on
  nonpositive mass or a ratio at least $1/\sqrt{\epsilon}$ for double
  precision machine epsilon. A high ratio can amplify rounding errors.
  Signed normalised weights serve only to integrate moments.
* [Quasi-Monte Carlo](qmc.R) uses deterministic Sobol points from
  [qrng](https://cran.r-project.org/web/packages/qrng/qrng.pdf), a wider
  Gaussian proposal, importance weights and antithetic pairs. We rescale
  to identity covariance and calibrate positive weights by QR to match
  additional Gaussian moments up to degree eight where feasible.
  The CSV files report the degree reached. The basic 512-point rule
  stops at degree two. A second design reflects each point through
  every combination of coordinate signs. That requires $2^r$ copies
  per point at rank $r$. No points are redrawn during fitting.

For multi-point rules the adapter integrates conditional partials
using the package's C moment calculations, including the direct REML
contraction. These approximate derivatives of the underlying integral.
Finite grids can give discrepancies with derivatives of the numerical
objective because the transform itself moves. We check this separately.
Laplace gets a numerical score only. Evaluating conditional derivatives at
the mode alone misses movement of the mode and curvature.

## 30 categories with independent logit variation

The [complete EFS fits](results/large.csv) used 29 smooths and four
threads. Both converged in five outer iterations. The [nested fit](large.R)
took 261.4 seconds compared with 329.4 seconds for the archived product
fit. This was 20.6% less elapsed time in these runs. Peak resident memory
for the whole process increased from 436 to 611 MiB. This prototype
uses a separate R adapter. The comparison includes any overhead from
that adapter and different background load during the two runs.

Across the 29 smoothing parameters the largest relative change was
4.59e-6. The maximum absolute change in a fitted mean log ratio was
7.98e-7. Relative change in log-ratio covariance was 1.21e-6 by
Frobenius norm. [Rescoring](compare-large.R) both fits with 11³ points
gave log likelihoods of −5646.967370 and −5646.967371 for product and
nested fits respectively. The common SD was 0.276553 for both.

[Fixed-parameter comparison](results/accuracy.csv) at the stage 8a
predictors. Log masses use all 105 samples and the 11³ product reference.
Derivative comparisons use the 15³ product on rows 38, 71 and 27,
covering the smallest and largest totals and the most sensitive row
in stage 8a. The two references differ in log mass by at most 1.18e-9
on those three samples. The inner and outer orders stay at 15. Entries
are maximum absolute differences. Seconds cover the log masses only.

| Rule | Points | Seconds | Log mass | Gradient | Hessian | Third |
|---|---:|---:|---:|---:|---:|---:|
| Product 7 | 343 | 3.38 | 2.42e-7 | 1.03e-5 | 9.95e-5 | 2.09e-3 |
| Sparse L4 | 297 | 2.89 | 6.18e-7 | 1.24e-5 | 1.15e-4 | 1.83e-3 |
| Nested L4 | 297 | 2.88 | 2.86e-7 | 6.92e-6 | 5.49e-5 | 8.35e-4 |
| Nested L5 | 513 | 4.94 | 1.17e-7 | 1.25e-6 | 2.79e-5 | 3.31e-4 |
| Sobol | 512 | 5.00 | 2.01e-5 | 5.02e-4 | 3.11e-3 | 5.68e-2 |
| Sobol | 2048 | 20.43 | 5.40e-6 | 5.44e-5 | 6.19e-4 | 1.04e-2 |
| Laplace | 1 | 0.075 | 7.27e-3 | — | — | — |

The maximum signed cancellation ratio was 2.38 for nested L4 and 6.49
for sparse L4. Central differences with step 1e-4 on one mean, the log
SD and one loading per axis differed from the integrated scores by
2.76e-6 for nested L4 and 2.65e-6 for product 7. The Laplace numerical
score differed from the product reference by 2.28e-3.

Fixing the Sobol points removes run-to-run randomness but leaves some
sensitivity to orientation. Flipping the first loading column preserves
the covariance. After undoing the corresponding change of score signs,
the 512-point Sobol score changed by up to 3.27e-4. Reflecting across
every axis reduced this discrepancy below 1e-13. Its third derivative
error was still 8.85e-2. The deterministic comparisons supply no
Monte Carlo standard errors.

## Complete small REML fits

[Three repetitions](results/repeated-fits.csv) of each six-category
fit used 48 samples, one smooth, three factors, zero independent SD
and outer BFGS. Numerical results agreed across repetitions.
[Median times](results/fits.csv) were 1.93 s for product 7, 1.51 s for
nested L4 and 7.49 s for Sobol 512. The 11³ fit gave a smoothing parameter
of 0.03623059. Relative changes for nested L4 were 1.30e-6 in smoothing
and 2.34e-6 in log-ratio covariance by Frobenius norm. Each fit was
rescored with the same 11³ rule. The rescored log likelihood excludes
the penalty, so it need not be largest for the reference REML fit.

Every outer fit reported convergence. Nested L3 and Sobol 128 also
raised inner step failures. Sobol 128 exceeded the per-sample 1e-4
integration warning threshold. The other ten designs ran without warnings.
Timings include postprocessing and exclude construction of candidate
rules. The product family performs its usual sensitivity check, while
the adapter checks against 11³. The prototype uses complete rules per
batch and bypasses NCV and node slicing.

## Small totals and covariance estimation

The [population experiment](population.R) enumerates all four-category
outcomes for each total, including zeros. The means and loading directions
are known. We maximise the expected approximate log mass over a single
multiplier of the true loadings. Its square is the fitted multiplier of
the residual covariance, with target one. A separate 41³ product over
the Gaussian prior provides the outcome probabilities. Reducing the
order to 31 changes individual probabilities by at most 7.73e-9.
We leave each candidate likelihood unnormalised over outcomes, as it
would be evaluated by an optimiser.

| Total | Outcomes | Laplace | Product 7 | Nested L4 | Sobol 512 |
|---:|---:|---:|---:|---:|---:|
| 3 | 20 | 0.843852 | 0.999943 | 0.999995 | 0.999813 |
| 8 | 165 | 0.950954 | 0.999952 | 1.000016 | 1.000044 |
| 15 | 816 | 0.972483 | 0.999967 | 1.000018 | 1.000185 |

The [results](results/population.csv) isolate the approximation effect
in one controlled example. They cannot establish a general bias rate.
At total three the Laplace masses sum to 0.98937 at the true parameters.
Its short evaluation time comes with a material shift in this example.

## Four and five factors

The [higher-rank study](ranks.R) uses 12 samples of 30 categories
generated with five factors and zero independent logit SD. It holds
the data fixed and retains the first three, four or five columns of
the generating matrix. The [comparisons](results/ranks.csv) use
a product of order 11 at each rank. They include derivatives for
each mean and loading and a second log mass after an orthogonal
rotation. Only the conditional multinomial score is required.

At rank four nested L5 used 1,809 points versus 2,401 for product 7,
with maximum score errors of 9.64e-6 and 8.77e-6. At rank five nested
L6 used 11,673 versus 16,807 points and the errors were 4.28e-6 and
1.02e-5. The 8,192-point Sobol score error at rank five was 4.19e-4.
These are fixed-parameter comparisons. Fitting higher ranks, testing
Hessians and third derivatives at those ranks, and checking whole-sample
NCV and QNCV with signed rules remain future work.

## Reproduction

Run from the package root with the stage 8a OpenMP build of inlaws
installed. The Sobol experiments require qrng. The archived runs used
arm64 macOS, R 4.6.2, mgcv 1.9-5 and qrng 0.0-11. Some runs overlapped.
The fixed evaluations and large fits are single timings. The small
REML fits use one thread, the 30-category fixed comparisons two, and
the two complete large fits four. All scripts here are excluded from
the source tarball. For Linux, replace the macOS time flag `-l` with
`-v`. Without an external time command, omit the two optional log paths
from the `compare-large.R` call.

```sh
s=tools/benchmark-mln/stage8b
b=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla "$s/check.R"
/usr/bin/time -l Rscript --vanilla tools/benchmark-mln/stage8a/fit.R "$b/fit.rds" 4 > "$b/fit.log" 2>&1
Rscript --vanilla "$s/reference.R" "$b/fit.rds" "$b/ref.rds"
Rscript --vanilla "$s/compare.R" "$b/ref.rds" "$b"
Rscript --vanilla "$s/run-fits.R" "$b"
Rscript --vanilla "$s/population.R" "$b"
Rscript --vanilla "$s/ranks.R" "$b"
/usr/bin/time -l Rscript --vanilla "$s/large.R" "$b/large.rds" 4 > "$b/large.log" 2>&1
Rscript --vanilla "$s/compare-large.R" "$b/fit.rds" "$b/large.rds" "$b" "$b/fit.log" "$b/large.log"
Rscript --vanilla "$s/report.R" "$b" "$b/stage8b.html"
```

For the interactive summary alone, run
`Rscript --vanilla tools/benchmark-mln/stage8b/report.R tools/benchmark-mln/stage8b/results stage8b.html`.
