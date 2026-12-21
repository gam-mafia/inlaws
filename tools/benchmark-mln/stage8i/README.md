# Stage 8i. Starting the first EFS coefficient fit

EFS still chooses the starting smoothing parameters from the ordinary
initial Hessian. For four or five factors, a small positive product rule
can then find a starting vector for the first coefficient solve. Keep the
current penalty, anchors, offsets and weights. Accept this vector only
when it improves the penalised likelihood on the requested grid. The
pilot uses up to 12 coarse Hessians and two full-grid value checks.
All subsequent fitting and smoothing selection use the requested rule.
The [algorithm](../../../inst/maths/multinomial-logistic-normal.md#efs-initialisation)
describes the step bounds and fallback. Supplying `start` to `gam()`
bypasses the pilot. For paired comparisons, the benchmark scripts use
the internal `efs.pilot` field to disable it on a single family object.

## Complete fits

All fits used REML with EFS, sparse level 5 and the
[stage 8f simulations](../stage8f/README.md). Times are elapsed seconds
including the pilot, smoothing selection, null fit and integration check.
Counts cover full-grid Hessians requested by mgcv including setup.

| Case | Reference | Total before | Total after | Calls before | Calls after | First solve before | First solve after |
| --- | --- | ---: | ---: | ---: | ---: | ---: | ---: |
| [large4](results/large4-time.csv) | 8h | 67.7 | 58.4 | 88 | 41 | 52 | 5 |
| [large5](results/large5-time.csv) | 8h | 227.2 | 138.8 | 117 | 44 | 76 | 3 |
| [mixed4](results/mixed4-time.csv) | 8g | 128.7 | 83.8 | 38 | 20 | 20 | 2 |
| [mixed5](results/mixed5-time.csv) | 8f | 577.1 | 414.1 | 43 | 26 | 19 | 2 |

The large cases use 30 categories, 105 samples, 29 smooths and four
threads. The mixed cases use eight or nine categories, 54 samples, one
smooth and two threads. Stage 8h did not change the mixed cases with an
estimated common SD. The mixed5 reference predates stage 8g, so that
row includes faster quadrature as well as the change of start.

[Final profiles](results/profile.csv) show where the savings arose. The
number of full-grid Hessians after the first solve was unchanged. For
large5, combining conditional derivatives across the factor grid took
106.1 s of the 130.4 s main fit. For mixed5, independent-logit quadrature
took 168.8 s of 195.9 s. The separate comparison against finer quadrature
took another 188.8 s. The column `outside_calls` includes the pilot,
setup and work by mgcv outside the observed likelihood calls.

Single-run times depend on system load. Some jobs overlapped with
package checks. In an earlier trial of the pilot, large4 took 37.9 s
and large5 took 99.2 s with the same Hessian counts. A
[paired rerun](results/paired4-time.csv) using the final installation
for both starts took 62.7 and 31.2 s for large4. The number of
calls is the more reproducible comparison. All measurements used Apple
silicon, R 4.6.2, mgcv 1.9-5 and OpenMP.

## Agreement

Across [large4](results/large4-agreement.csv),
[large5](results/large5-agreement.csv), [mixed4](results/mixed4-agreement.csv)
and [mixed5](results/mixed5-agreement.csv), the largest absolute differences
were 6.06e-8 for coefficients, 1.15e-6 for log smoothing parameters and
1.05e-6 or less for deviance. These are independently optimised fits.
The pilot can lead to another local optimum on other data.

In [12 additional comparisons](results/sensitivity.csv) both starts
converged. Each uses 48 samples, one smooth, an offset, unequal weights
including zeros, four or five factors and either low or high totals.
Five cases reversed the signs of entire loading columns. After aligning
these signs the maximum coefficient difference was 8.42e-12. The
largest relative Frobenius error in the fitted covariance was 1.51e-12
or less. Case 7 raised the same warnings under both starts about nearly
dependent factors and a diagonal loading close to zero. Check the rank
and choice of anchors in such cases.

## Reproduction

Run from the package root with the current package installed. Use
`no-pilot` for a control in the same installation. This isolates the
pilot even for mixed5. The historical comparison in the table used
the archived stage 8f fit for that row. The fit script checks full
convergence. The comparison scripts stop if agreement exceeds their
tolerances.

```sh
set -e
b=tools/benchmark-mln
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for case in large4 large5 mixed4 mixed5; do
  Rscript --vanilla "$b/stage8f/fit.R" "$case" "$out/$case-cold" no-pilot
  Rscript --vanilla "$b/stage8f/fit.R" "$case" "$out/$case"
  Rscript --vanilla "$b/stage8g/complete.R" "$out/$case-cold.rds" "$out/$case.rds" "$out/$case"
done
Rscript --vanilla "$b/stage8i/profile.R" "$out" "$out/profile.csv"
Rscript --vanilla "$b/stage8i/sensitivity.R" "$out/cold.rds" no-pilot
Rscript --vanilla "$b/stage8i/sensitivity.R" "$out/pilot.rds"
Rscript --vanilla "$b/stage8i/compare.R" "$out/cold.rds" "$out/pilot.rds" "$out/sensitivity.csv"
```
