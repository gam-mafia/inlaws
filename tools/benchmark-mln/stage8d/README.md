# Stage 8d. Four and five residual factors

Use `rank = 4` or `rank = 5` for additional residual associations. Loadings,
means and any estimated log SDs are optimised in one call to `gam()`.
The likelihood integrates out independent Gaussian scores for each sample.
The [mathematical notes](../../../inst/maths/multinomial-logistic-normal.md#multiple-residual-factors)
describe the triangular anchors and the quadrature rules.

```r
library("inlaws")
f <- multinomial_logistic_normal(29, rank = 4, sparse_level = 5)
form <- multinomial_logistic_normal_formula(y ~ s(x, k = 4, bs = "cr"), f)
g <- mgcv::gam(form, family = f, data = d, method = "REML", optimizer = "efs")
```

Omit `sparse_level` for the default product of seven points per axis.
For these ranks, **start at level 5 if using a sparse grid**. Compare
covariances, effective degrees of freedom and predictive scores at a
second order. The automatic check compares fitted joint log masses with
a positive product rule. It cannot certify derivative accuracy or stable
smoothing selection.

| Factors | Level 4 | Level 5 | Level 6 | Product 7 | Product 9 |
|---:|---:|---:|---:|---:|---:|
| 4 | 753 | 1,809 | 3,537 | 2,401 | 6,561 |
| 5 | 1,561 | 4,353 | 11,673 | 16,807 | 59,049 |

The level is the total budget for products of differences of nested
rules. In five dimensions at level 5, 360 of 4,713 candidate points
have zero weight after combining contributions. The product grid caps
of 26 and 13 nodes per axis respectively keep the number of requested
points within the previous maximum of 80³. Products count the nodes
retained by the Hermite rule, including when high-order tail weights
round to zero.

## Complete fits for sparse 30-category counts

The [simulation](community.R) has 105 compositions with varying totals
and 29 separate smooths. The [EFS fits](large.R) estimate 110 and 135
free loadings respectively and fix independent logit variation to zero.
Both use level 5 with four threads. Each test row has fresh independent
factor scores at the corresponding training covariates.

| Factors | Zero counts | EFS iterations | Seconds | Peak RSS (MiB) | Max absolute change in test log mass |
|---:|---:|---:|---:|---:|---:|
| 4 | 25.9% | 9 | 174.1 | 669 | 8.62e-7 |
| 5 | 25.8% | 8 | 698.9 | 795 | 2.95e-6 |

[Rescoring](results/large.csv) uses the product of nine points per
axis at the same coefficients. Both fits converged.
The relative Frobenius errors of the centred logit covariances were
45.9% and 52.0%. Correlations of posterior mean training scores with
generating scores after Procrustes alignment ranged from 0.879 to 0.954 for
rank 4 and 0.860 to 0.934 for rank 5. The simulated data differ by rank, so
these comparisons describe individual fits. Small quadrature errors
give little information about how well a single data set identifies
the covariance.

The [fit checks](collect.R) also exercise predictions with standard errors,
simulation at new totals and all 3,150 randomised PIT values per fit
from `gratia::quantile_residuals()`.

## Smoothness selection

The [small simulations](small.R) have 30 rows, one smooth, fixed zero
independent SD and a full set of factors for five or six categories.
[All 16 outer optimisations](results/fits.csv) converged at levels 4
and 5. Rank 4 QNCV at level 4 reported an inner step failure with maximum
relative gradient 2.4e-8. At level 5, the largest difference in individual
log masses from product 9 across all methods was below 1e-7.

| Rank | Method | Level 4 smoothing parameter | Level 5 smoothing parameter |
|---:|---|---:|---:|
| 4 | REML with BFGS | 0.053178 | 0.053184 |
| 4 | REML with EFS | 0.046210 | 0.046210 |
| 4 | NCV | 0.311578 | 0.311590 |
| 4 | QNCV | 0.302158 | 0.302207 |
| 5 | REML with BFGS | 0.047720 | 0.047739 |
| 5 | REML with EFS | 0.040590 | 0.040590 |
| 5 | NCV | 1.467e-5 | 1.872e-5 |
| 5 | QNCV | 3928.2 | 4078.8 |

The [NCV](results/stress-NCV.csv) and [QNCV](results/stress-QNCV.csv)
stress tests delete three whole compositions together and reverse
the prediction order within each group. In those tables, 7 in the
level column denotes a product rule with seven points per axis.
The 27-row rank 4 example failed to converge at level 4 for both
methods. Both converged at level 5 and with product 7. A small change
in fitted log masses can accompany a change in convergence.

In the 30-row rank 5 NCV example, smoothing parameters across four
rules ranged from 1.01e-5 to 1.91e-5. [Fixing these values](results/sensitivity.csv)
and refitting on the same level 5 grid gave 2.99989 to 2.99994 effective
degrees of freedom. The maximum absolute change in expected proportions
from the level 5 choice was 4.11e-6. In the same example, QNCV always
chose a nearly linear smooth (1.00025 to 1.00030 effective degrees of
freedom). Varying only its smoothing parameter changed the predicted
proportions by at most 1.65e-6 from its level 5 choice. In this example
changing the criterion had a larger effect than changing the rule.
For QNCV, `criterion` is the quadratic approximation and `held_out_loss`
rescores the neighbourhood predictors with product 9. These predictors
use mgcv's approximate deletion updates. No held-out residual scores enter
the calculation.

## Independent variation and integration checks

[Jointly estimating a common log SD](results/dispersion.csv) with one
smooth and the loadings used 54 samples and level 5. The generating
SD was 0.26. Both EFS fits converged with two threads. The four-factor
fit for eight categories estimated 0.224 in 287.6 seconds. The five-factor
fit for nine categories estimated 0.255 in 849.1 seconds. Across both
fits the largest absolute change in log mass from switching to product 9
at the fitted coefficients was 1.50e-7.

A [timed repeat](results/profile.csv) of the four-factor fit gave
the same smoothing parameter and estimated SD. Of 222.2 seconds,
111.3 went to the main fit, 89.3 to the separate intercept-only fit for
null deviance and 21.7 to the automatic quadrature check. The last two
steps together took half the elapsed time. The null fit is a promising
target for optimisation without weakening the accuracy check.

- In [30- and 70-category mixed examples](results/mixed.csv) the smallest
  and largest totals were evaluated with a common SD of 0.32. At level 5,
  the maximum absolute difference from product 9 was 5.81e-7 for a log
  mass and 1.87e-6 for a score component. For 70 categories and five
  factors, the two-row score took 1.98 seconds at level 5 and 7.29
  seconds with product 7. These timings cover just one evaluation.
- [Native and R calculations](results/reference.csv) of log mass and
  derivatives through order three agreed within 2.2e-13 at matched
  rules over both ranks and all three sparse levels. Separate package
  tests use a fixed Gaussian product over the prior, finite differences,
  alternative references and vanishing loadings.
- The [direct third-derivative contractions](results/trace.csv) used for
  REML gradients agreed with directional finite differences of the score
  to within 3.2e-6. With 70 categories, one estimated SD and five factors,
  there are 405 predictors. Storing all unique third derivatives as
  doubles takes 85.1 MiB per sample before any other storage. The direct
  calculation avoids that array. NCV and QNCV still need packed blocks.
  The 70-category cases here are numerical checks at fixed parameters.
- The [response and diagnostic checks](results/prediction.csv) use the
  first row of each of eight simulations with 30 or 70 categories,
  four or five factors, and independent SD 0 or 0.32. Four independently
  shifted Sobol integrations of 65,536 points including antithetic pairs
  gave maximum estimated reference standard errors 4.38e-6 for expected
  proportions and 1.66e-4 for marginal count CDFs. Maximum absolute
  differences from the package were 6.57e-5 and 8.25e-4 respectively.
  Large SDs and extreme tails can be less accurate.

## Reproduction

Run from the package root with this checkout installed. The prediction
benchmark also uses `qrng`. The fit checks use `gratia` (0.12.1 here).
The timing command below is for macOS.
The results are single runs on Apple silicon with R 4.6.2, mgcv 1.9-5
and OpenMP. Other benchmarks and package checks overlapped some runs.

```sh
b=tools/benchmark-mln/stage8d
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
Rscript --vanilla "$b/fits.R" "$out"
Rscript --vanilla "$b/fits.R" "$out" stress
Rscript --vanilla "$b/sensitivity.R" "$out"
Rscript --vanilla "$b/dispersion.R" "$out"
Rscript --vanilla "$b/dispersion.R" "$out" profile
Rscript --vanilla "$b/mixed.R" "$out"
Rscript --vanilla "$b/trace.R" "$out"
Rscript --vanilla "$b/reference.R" "$out"
Rscript --vanilla "$b/prediction.R" "$out/prediction.csv"
for rank in 4 5; do
  key="$out/large-$rank"
  /usr/bin/time -l Rscript --vanilla "$b/large.R" "$rank" 5 4 "$key.rds" > "$key.log" 2>&1
done
Rscript --vanilla "$b/collect.R" "$out/large.csv" "$out/large-4.rds" "$out/large-5.rds"
```
