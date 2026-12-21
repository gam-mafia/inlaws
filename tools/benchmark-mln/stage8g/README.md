# Stage 8g. Independent-logit integration

The Jacobian of the cubic change of variable is
`1 + t (3 t - 2) = 3 (t - 1/3)^2 + 2/3`, where t is the skew
coefficient times the quadrature coordinate. It is positive. Multiply
the rescaled weights by this factor before normalisation, saving a
`log1p` per node. The same normaliser and weights apply to the value
and all derivatives. The rule, modes and convergence checks are unchanged.

Keep the original log weights if any count in the block exceeds 100,000
or if the joint log mass at the inner mode falls below `log(DBL_MIN)`.
The latter is a numerical safeguard. In exceptionally small tails the
order of operations can affect centred third derivatives.

## Results

The [complete EFS fit](results/mixed4-time.csv) for 54 compositions,
eight categories and four factors took 128.7 s compared with 143.9 s
in stage 8f. The main fit took 103.6 s compared with 113.6 s, with 38
Hessian calls in each run. The [largest coefficient change](results/mixed4-agreement.csv)
was 1.88e-15. The fitted deviance was unchanged.

In the [two-row evaluations](results/mixed.csv) at 30 and 70 categories,
four and five factors, the median times dropped by 4–12% across
orders zero to two. The amounts allocated by R were unchanged.
The largest absolute difference in a value, score or Hessian was
7.47e-14. The [signed grid comparisons](results/reference.csv)
against R at levels 4–6 agreed to 2.12e-13 through order three.

The [stress test](results/stress.csv) compares 1,491 inputs at 7, 15
and 60 nodes with the preceding C code. The maximum absolute change
divided by one plus the absolute reference value was 1.56e-11 or
less. The large-count cases matched exactly. These extremes check
preservation of the previous arithmetic. Cancellation can affect
the reference derivatives themselves.

## Reproduction

Run at the package root with the two versions installed separately.
Use the same BLAS settings, for example in the commands below.
`measure.R` reports medians of three timed evaluations on two threads.
It checks repeatability and measures cumulative R allocations above
4 KiB in a separate call using `Rprofmem`. The inputs have the smallest
and largest totals from each [simulated data set](../stage8f/inputs.R).
The complete fits are single runs. Some jobs overlapped. All timings
here used Apple silicon, R 4.6.2, mgcv 1.9-5 and OpenMP.

```sh
b=tools/benchmark-mln
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for tag in f g; do
  if test "$tag" = f; then export R_LIBS="$LIB8F"; else export R_LIBS="$LIB8G"; fi
  Rscript --vanilla "$b/stage8g/measure.R" mixed "$out/$tag"
  Rscript --vanilla "$b/stage8f/fit.R" mixed4 "$out/$tag/mixed4"
done
R_LIBS="$LIB8F" Rscript --vanilla "$b/stage8g/stress.R" "$out/old.rds"
Rscript --vanilla "$b/stage8g/stress.R" "$out/old.rds" "$out/stress.csv"
Rscript --vanilla "$b/stage8d/reference.R" "$out"
Rscript --vanilla "$b/stage8g/compare.R" "$out/f" "$out/g" "$out/mixed.csv"
Rscript --vanilla "$b/stage8g/complete.R" "$out/f/mixed4.rds" "$out/g/mixed4.rds" "$out/mixed4"
```
