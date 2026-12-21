# Faster NCV gradients for multinomial logistic-normal GAMs

Stage 6a replaces the neighbourhood deletion **gradient** calculation
for `multinomial_logistic_normal()` with a C routine in inlaws. It keeps
the stage 5 likelihood, quadrature, packed derivatives, row blocking,
NCV and QNCV criteria, and BFGS optimiser. The public interface is
unchanged. This has no effect on REML fitting or other families.

## Complete fits

All fits use the [stage 5 design](../stage5/README.md) with 30 categories,
105 samples, 29 independent smooths and 35 disjoint deletion groups of
three complete count vectors. Each model estimates a common independent
logit SD in addition to the stated number of factors. Cells give
**fit CPU seconds / peak resident MiB**. Speed-up compares the default
with stage 5.

| Factors | Method | Stage 5 | Stage 6a default | Speed-up | Shift first |
|---:|---|---:|---:|---:|---:|
| 0 | NCV | 58.77 / 312 | 36.09 / 313 | 1.63× | 36.78 / 296 |
| 0 | QNCV | 56.52 / 307 | 33.50 / 327 | 1.69× | 34.42 / 317 |
| 1 | NCV | 791.58 / 510 | 434.99 / 523 | 1.82× | 335.81 / 546 |
| 1 | QNCV | 1032.73 / 543 | 565.73 / 529 | 1.83× | 424.89 / 530 |
| 2 | NCV | 2535.32 / 706 | 1359.41 / 668 | 1.87× | 1234.10 / 692 |
| 2 | QNCV | 2432.60 / 694 | 1243.92 / 688 | 1.96× | 1095.62 / 680 |

The [timings](results/fits-comparison.csv) give one full `gam()` run per
case and implementation, including null-model calculation. CPU seconds
are user plus system time. Peak resident memory in MiB covers the whole
worker, including startup, setup and saving the fit. Wall times are
sensitive to the number of concurrent jobs. Each worker used one thread.
The reference runs are the original stage 5 timings on the same machine
with arm64 macOS, R 4.6.2 and mgcv 1.9-5. The experimental version was
timed before adding the reference-order kernel. The matched solution
checks used the final build containing all three code paths.

The default reduced fit CPU time by 39–49%. Peak resident memory
changed by −5.4% to +6.4% across these fits. The two-factor fits used
38 MiB less for NCV and 6 MiB less for QNCV. There is no consistent
reduction in peak memory.

All six default fits converged in the same number of outer iterations
as stage 5. All 14 checked components agreed exactly for each fit,
including the covariance estimates `Vp`, `Vc` and `Vg`, expected
proportions and all 29 smoothing parameters.
Exact agreement here describes these runs on this platform. Different
BLAS libraries, compilers or hardware may change rounding.

The solver shares workspace across neighbourhoods. In the 70-category
two-factor model with 414 coefficients, 207 predictors and 69 smoothing
parameters, its main temporary arrays total about 1.93 MiB. The full set
of coefficient Hessian derivatives alone takes 90.2 MiB.
The third partials for a five-row block take another 57.2 MiB. Both
allocations are unchanged. These are array sizes, separate from the
measured process high-water marks.

## Why calculation order matters

A neighbourhood has one coefficient shift and one derivative of that
shift per log smoothing parameter. The C routine forms their right hand
sides together. It uses the full inverse penalised Hessian to precondition
the conjugate-gradient solves and keeps the signs of the deleted Hessian
contributions. Offsets and held-out scoring remain in the common R callback.
See the [derivation](../../../inst/maths/multinomial-logistic-normal.md).

* **Reference order, the default.** Contract the packed third partials
  with the smoothing directions first. Process all directions side by
  side, using the symmetry of each predictor slice. Each direction keeps
  the original summation order. With P predictors and S smoothing
  parameters, this part still costs O(S P³). It shares memory reads and
  index calculations and uses an accumulator of P S doubles.
* **Shift first, experimental.** Contract the third partials with the
  deletion shift first. Then multiply the resulting symmetric matrix
  by all smoothing directions. This reduces the contraction to
  O(P³ + S P²), with a change in floating-point rounding.

At identical coefficients and smoothing parameters, the two expressions
give the same mathematical derivative. Small changes in the gradient can
send BFGS down a different path. In the one-factor QNCV fit the shift-first
version took 143 outer steps versus 149. The objective changed by 0.000519
on a scale of 5990.48 and the largest expected proportion difference was
0.0000552. One smoothing parameter changed from 256,571 to 10,093. Both
fits reported convergence. The fitted `Vg` includes the BFGS approximation
to inverse curvature and also changed. The raw gradient cross-product
before that adjustment is checked separately. For this reason the
shift-first implementation is retained as a benchmark alternative.

[Full fit differences](results/fits-agreement.csv) include coefficients,
expected proportions, held-out links and their derivatives, smoothing
parameters and covariance estimates. Scaled error is the absolute
difference divided by one plus the absolute reference value. These
differences include the outer optimisation. [Matched solutions](results/at-solution.csv)
hold each of the reference and shift-first optima fixed and evaluate
all three routines there. The saved criterion is checked against an
independent reconstruction of the penalised system in prediction coordinates.
At all 12 sets of estimates, the default reproduced the five reference
outputs exactly. The largest absolute difference for the experimental
version was 3.46e-14. Reconstructed criteria were within 1.37e-11
of those saved by `gam()`.

## One score and gradient

Each case starts at the same saved EFS solution with all 29 or 69 smoothing
directions. Fitting is excluded from these timings. Each cell gives
**median CPU seconds / median peak resident MiB** from three fresh
workers per implementation.
Timing includes the likelihood and Hessian derivatives, deletion updates
and CV scoring. The two 70-category factor probes calculate global
derivatives for all 180 samples but delete and predict only the first
and last triples. All other cases use every neighbourhood.

| Categories | Factors | Method | Folds | Stage 5 | Stage 6a default | Shift first |
|---:|---:|---|---:|---:|---:|---:|
| 30 | 2 | NCV | 35 | 21.71 / 519 | 9.71 / 465 | 6.94 / 506 |
| 30 | 2 | QNCV | 35 | 18.20 / 519 | 8.61 / 505 | 5.67 / 516 |
| 70 | 0 | NCV | 60 | 31.60 / 477 | 8.41 / 488 | 3.68 / 521 |
| 70 | 0 | QNCV | 60 | 30.22 / 491 | 8.49 / 471 | 3.82 / 495 |
| 70 | 1 | QNCV | 2 | 14.37 / 928 | 9.92 / 906 | 9.25 / 969 |
| 70 | 2 | QNCV | 2 | 53.79 / 1137 | 46.60 / 1042 | 42.63 / 1164 |

The reference and shift-first measurements alternate which runs first.
The reference-order kernel was developed afterwards and measured in its
own series. [Raw runs](results/evaluations.csv) separate coefficient
derivatives from the CV callback. [Component checks](results/agreement.csv)
compare scores, gradients, held-out links, held-out derivatives, gradient
cross-products, likelihoods, coefficient scores and Hessian derivatives before the
optimiser can amplify rounding differences. The driver fails on any
non-finite discrepancy or a maximum scaled difference of 1e-7 or more.

All ten checked components agreed exactly with the reference for the
default in all 18 comparisons. For the shift-first alternative the
largest absolute difference was 1.78e-15. In the 70-category two-factor
case, the median time for the CV callback fell from 14.45 seconds to
2.59 seconds with the default. Most time in this particular probe
went into calculating derivatives for the full data. Do not extrapolate
from two deletion groups to a full fit.

## Memory allocation during cross-validation

[Allocation profiles](results/allocations.csv) use `Rprofmem()` around
one complete CV callback per case, separately from the timing runs.
The inputs match the EFS evaluations above. All neighbourhoods were
included. Each comparison reproduced the score, gradient, held-out links
and their derivatives, and gradient cross-product exactly.

| Categories | Factors | Method | Stage 5 MiB | Stage 6a default MiB | Change |
|---:|---:|---|---:|---:|---:|
| 30 | 2 | NCV | 534.6 | 527.9 | −1.3% |
| 30 | 2 | QNCV | 511.5 | 504.8 | −1.3% |
| 70 | 0 | NCV | 169.8 | 148.9 | −12.3% |
| 70 | 0 | QNCV | 177.2 | 156.3 | −11.8% |

These totals sum all allocations with byte counts recorded by R during
the callback. They exclude page events, allocations made outside R's
allocator and the preceding calculation of Hessian derivatives. Memory
can be reused repeatedly during a call, so allocation volume can exceed
peak resident memory.

## Profiles

In the same [30-category QNCV replay](results/replay.csv) as stage 5,
the native deletion solver accounted for 77.7% of CPU samples originally,
34.8% with the new default, and 7.3% with the experimental calculation.
Regenerating third derivatives in the blocked callback took 31.7% with
the default. Retaining the full array at 30 categories reduced the
default replay from 8.50 to 6.55 CPU seconds. Both modes agreed within
9.1e-13. This is a separate single evaluation.

The [70-category common-SD profile](results/prefix.csv) stopped after
three QNCV gradient calls during BFGS initialisation. The reference
took 77.3 fit CPU seconds, the default took 28.4 and the experimental
version took 13.8. The respective deletion solver shares were 92%, 74%
and 49%. These are short profiles including initialisation. No 70-category fit
was run to convergence for this comparison.

## Reproduction

To explore the archived results, run this from the package root with
`jsonlite` installed. It creates a standalone interactive HTML file.

```sh
s6=tools/benchmark-mln/stage6a
Rscript --vanilla "$s6/report.R" "$s6/results" /tmp/mln-stage6a.html
```

To repeat the benchmarks, use macOS with `/usr/bin/time -l` or Linux
with GNU time. The internal setting `inlaws.mln.stage` selects a code
path. Its values 4, 5 and 6 select the stage 5 reference,
shift-first contraction and reference-order default, respectively.
The stage 5 driver defaults to 4 for historical reproducibility. Use the
same installed build for every comparison.

```sh
bench=$(mktemp -d)
mkdir "$bench/lib"
R CMD INSTALL -l "$bench/lib" .
export R_LIBS="$bench/lib"
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
s5=tools/benchmark-mln/stage5
s6=tools/benchmark-mln/stage6a
ref="$bench/4"

# Skip the reference fits if the original stage 5 output is already available.
Rscript --vanilla "$s5/run.R" "$ref" timed 30-105-mln2-efs \
  70-180-mln0-efs 70-180-mln1-efs 70-180-mln2-efs

# Complete fits can take hours. To reuse stage 5, link the original directory at $bench/4.
for stage in 4 5 6; do
  out="$bench/$stage"
  MLN_STAGE=$stage Rscript --vanilla "$s5/run.R" "$out" timed \
    30-105-mln0-ncv 30-105-mln0-qncv 30-105-mln1-ncv \
    30-105-mln1-qncv 30-105-mln2-ncv 30-105-mln2-qncv
  Rscript --vanilla "$s5/collect.R" "$out"
done

Rscript --vanilla "$s6/compare-fits.R" "$ref" "$bench/5" reordered
Rscript --vanilla "$s6/compare-fits.R" "$ref" "$bench/6"
Rscript --vanilla "$s6/at-solution.R" "$ref" "$bench/5"
Rscript --vanilla "$s6/evaluate.R" "$ref" "$bench/evaluations" 3
# Optional on builds of R with memory profiling enabled.
Rscript --vanilla "$s6/allocations.R" "$ref" "$bench/allocations"

for stage in 4 5 6; do
  out="$bench/profile-$stage"
  MLN_STAGE=$stage MLN_PROFILE_GRADIENTS=3 MLN_CPU_SECONDS=190 \
    Rscript --vanilla "$s5/run.R" "$out" profile 70-180-mln0-qncv
  Rscript --vanilla "$s5/collect.R" "$out"
  cp "$ref/30-105-mln2-efs-timed.rds" "$out/"
  MLN_STAGE=$stage Rscript --vanilla "$s5/replay.R" "$out"
done

Rscript --vanilla "$s6/summarise.R" "$bench" "$bench/results"
Rscript --vanilla "$s6/report.R" "$bench/results" "$bench/summary.html"
```

The two 70-category factor probes allow 240 CPU seconds per worker.
Raw model objects and profiles stay outside the source checkout.
