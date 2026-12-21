# Stage 8a. A three-factor reference model

Use `multinomial_logistic_normal(K, rank = 3)` to integrate three independent
standard normal scores per sample out of the joint count mass. The loadings are fitted jointly with the mean and dispersion
predictors. See the [mathematical notes](../../../inst/maths/multinomial-logistic-normal.md#two-or-three-residual-factors)
for identification and the derivative calculations.

## Complete fit at 30 categories

The [simulation](community.R) uses the stage 5 smooth means and totals,
two residual directions from that simulation and a third direction
varying at twice the angular frequency. It includes a common logit SD
of 0.32 in addition to the three factors. Of the 105 by 30 counts,
26.2% are zero. The [fit](fit.R) has 29 separate smooths, one log SD
and 84 loading intercepts, giving 114 predictors and 201 coefficients.

With seven nodes per factor axis, the EFS fit converged in five outer
iterations. The initial reference run took 308.4 seconds with four
threads and reached 492 MiB peak resident memory. This run preceded
the node batching change. The 30-category EFS fit needs only second
derivatives and fits the entire rule for a row in memory. Repeating the
fit with the final code during package checks took 329.4 seconds and
436 MiB. Both fits produced bitwise identical coefficients, smoothing
parameters, link predictions, log likelihood, REML criterion, `Vp`,
effective degrees of freedom, deviance and null deviance.

The [recovery results](results/recovery.csv) describe one simulation.
After Procrustes alignment the correlation between the centred fitted
and simulated loadings was 0.953. The correlations between conditional
mean scores and generating scores were 0.920, 0.853 and 0.890.
The estimated independent SD was 0.277. The centred logit covariance
had relative Frobenius error 0.489, so good alignment of directions
did not imply precise covariance recovery.

The [secondary test](../../secondary-tests/test-multinomial-logistic-normal-rank3.R)
fits a smaller, six-category example with no independent residual noise.
It covers REML with BFGS and EFS, NCV and QNCV, including reordered
neighbourhoods that hold out complete samples. It also checks that
rotating loadings and score covariances preserves the fitted contribution.

## Accuracy at the fitted predictors

Changing only the factor rule from seven to eleven nodes per axis
changed the [individual log masses](results/row-masses.csv) by at most
2.42e-7 across 105 samples. Derivatives can be more sensitive.
The [derivative comparison](results/sensitivity.csv) uses the smallest
and largest sample totals and the row with the largest change in log
mass. The table shows maximum absolute differences from 15 nodes per
axis, holding the inner and outer orders fixed at 15. The comparison
rule is itself an approximation.

| Nodes per axis | Points | Log mass | Gradient | Hessian | Third derivatives |
|---:|---:|---:|---:|---:|---:|
| 5 | 125 | 1.93e-5 | 2.00e-4 | 2.97e-3 | 5.36e-2 |
| 7 | 343 | 2.43e-7 | 1.03e-5 | 9.95e-5 | 2.09e-3 |
| 9 | 729 | 2.02e-8 | 4.59e-7 | 5.85e-6 | 1.09e-4 |
| 11 | 1331 | 1.17e-9 | 1.61e-8 | 3.99e-7 | 6.48e-6 |
| 13 | 2197 | 4.41e-11 | 9.76e-10 | 2.52e-8 | 4.23e-7 |

For independent small-case checks see the [numerical tests](../../../inst/tinytest/test-multinomial-logistic-normal-rank3-numerics.R).
These include direct integration over three Gaussian contrasts,
finite differences, the rank-two limit, the R derivative implementation
and contractions with a symmetric metric.

## Memory at 70 categories

The [worker](worker.R) evaluates the model at the generating parameters
with two threads. The likelihood and predictor Hessian over 180 samples
took 16.6 seconds and 423 MiB. No full model was fitted at this size.
The next comparison evaluates **one sample** through third order, as
needed for NCV and QNCV. It excludes the coefficient calculations,
neighbourhood deletion and smoothing parameter search.

| Nodes per axis | Whole grid (s) | Batches (s) | Whole grid (MiB) | Batches (MiB) |
|---:|---:|---:|---:|---:|
| 7 | 1.04 | 1.30 | 418 | 452 |
| 11 | 3.97 | 5.00 | 906 | 502 |

Combining two partial integrals has a storage cost. The default keeps
the smaller grid together and splits the larger one for this model.
The [largest absolute difference](results/agreement.csv) between the
two calculations was 3.39e-13. Both give the same log masses.

These [timings](results/timings.csv) are single runs on arm64 macOS,
R 4.6.2 and mgcv 1.9-5. Elapsed and CPU time cover the indicated
calculation. Peak resident memory covers the entire worker including
startup, setup and serialization. Some runs overlapped with other tests.

## Reproduction

Run from the package root with an OpenMP build of inlaws installed.
These development scripts are excluded from the source tarball. The
example uses macOS time flags. On Linux replace `-l` with `-v`.

```sh
s=tools/benchmark-mln/stage8a
b=$(mktemp -d)
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
/usr/bin/time -l Rscript --vanilla "$s/fit.R" "$b/fit.rds" 4 > "$b/fit.log" 2>&1
for key in whole-7 sliced-7 whole-11 sliced-11 hessian-7; do
  /usr/bin/time -l Rscript --vanilla "$s/worker.R" "${key%-*}" "${key#*-}" 2 \
    "$b/$key.rds" > "$b/$key.log" 2>&1
done
Rscript --vanilla "$s/validate.R" "$b/fit.rds" "$b/results"
Rscript --vanilla "$s/collect.R" "$b" "$b/results"
Rscript --vanilla "$s/report.R" "$b/results" "$b/stage8a.html"
```

To explore the archived results without fitting models, run
`Rscript --vanilla tools/benchmark-mln/stage8a/report.R tools/benchmark-mln/stage8a/results stage8a.html`.
