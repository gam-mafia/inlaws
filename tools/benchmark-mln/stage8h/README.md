# Stage 8h. Multinomial calculations for factor models

For zero independent SDs and totals up to 100,000, compute the multinomial
coefficient once per composition. Shift the logits, normalise and evaluate
the mass and score in C. Reconstruct the packed conditional Hessian from
the probabilities, their complements and the total for blocks of up to
64 nodes. A fixed summation order makes the result independent of the
number of workers. Larger totals and third derivatives retain the earlier
calculation. This changes neither the integration grid nor the target.

## Results

[Two-row evaluations](results/zero.csv) used compositions with the lowest
and highest totals in each simulated data set. The times below cover
the value, score and Hessian. Allocations are cumulative sizes above
4 KiB in Rprofmem in a separate evaluation. They exclude smaller
allocations and do not measure peak resident memory.

| Categories | Factors | Before (ms) | After (ms) | Before (MiB) | After (MiB) |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 30 | 4 | 29.5 | 15.2 | 34.7 | 4.8 |
| 30 | 5 | 77.1 | 42.9 | 85.4 | 10.8 |
| 70 | 4 | 123.4 | 66.7 | 118.9 | 12.9 |
| 70 | 5 | 372.8 | 212.2 | 303.9 | 24.3 |

Likelihood-only evaluations sped up by 3.74–5.93 times. The maximum
absolute discrepancy across values, scores and Hessians was 5.33e-13.

Complete level 5 EFS fits used 105 samples, 30 categories, 29 independent
smooths and four threads. Both fits used the same number of Hessian
evaluations as before. The [four-factor fit](results/large4-time.csv)
took 67.7 s compared with 126.4 s at stage 8g, with 88 calls. The
[five-factor fit](results/large5-time.csv) took 227.2 s compared with
469.1 s at stage 8f, with 117 calls. Stage 8g left this zero SD path
unchanged. Deviances were identical. The largest absolute coefficient
and log smoothing parameter differences across the
[four-factor](results/large4-agreement.csv) and
[five-factor](results/large5-agreement.csv) fits were 1.13e-13 and
1.75e-12 respectively.

## Reproduction

Use separate installations on the same machine and run these commands
from the package root. The two-row results are medians of three timed
evaluations with two threads. Complete fits are single runs and some
jobs overlapped. Timings are illustrative. Measurements used Apple
silicon, R 4.6.2, mgcv 1.9-5 and OpenMP.

```sh
b=tools/benchmark-mln
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for tag in g h; do
  if test "$tag" = g; then export R_LIBS="$LIB8G"; else export R_LIBS="$LIB8H"; fi
  Rscript --vanilla "$b/stage8g/measure.R" zero "$out/$tag"
  for case in large4 large5; do
    Rscript --vanilla "$b/stage8f/fit.R" "$case" "$out/$tag/$case"
  done
done
Rscript --vanilla "$b/stage8g/compare.R" "$out/g" "$out/h" "$out/zero.csv"
for case in large4 large5; do
  Rscript --vanilla "$b/stage8g/complete.R" "$out/g/$case.rds" "$out/h/$case.rds" "$out/$case"
done
```
