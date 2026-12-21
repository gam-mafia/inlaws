# Stage 8c. Nested integration for three factors

The family now accepts an optional nested grid. The model, predictors
and reference contrasts are unchanged.

```r
library("inlaws")
f <- multinomial_logistic_normal(29, rank = 3, sparse_level = 4)
form <- multinomial_logistic_normal_formula(y ~ s(x, k = 4, bs = "cr"), f)
fit <- mgcv::gam(form, family = f, data = d, method = "REML", optimizer = "efs")
```

Level 4 uses 297 points and level 5 uses 513. Omit `sparse_level` for
a product rule. Set `factor_nodes` only with that product rule. In the
30-category example, product 7 uses 343 points. With all independent
SDs fixed below 0.05, the three-factor product default is 15 per axis.

**Start with level 4 for a three-factor comparison.** Check the fitted
covariance and smoothing parameters against a product fit, particularly
for small totals or large dispersion. Extra nodes can improve some
quantities while barely changing others. The fixed grid weights can be
negative. The implementation stops on a nonpositive mass or severe
cancellation. At the final fit the sensitivity check compares individual
log masses with a finer positive product rule. The score helper uses
positive product weights for posterior covariances. See the
[mathematical notes](../../../inst/maths/multinomial-logistic-normal.md#two-or-three-residual-factors)
for construction and signed integration.

## Complete EFS fit at 30 categories

The [simulation](../stage8a/community.R) has 105 whole compositions,
29 separate smooths, one independent logit SD and 84 free loading
intercepts. The [package fit](large.R) used four threads. All three
runs below converged in five iterations.

| Rule | Points | Elapsed seconds | Peak resident MiB |
|---|---:|---:|---:|
| Product 7, stage 8a | 343 | 329.4 | 436 |
| Nested 4, stage 8b prototype | 297 | 261.4 | 611 |
| Nested 4, stage 8c package | 297 | 303.7 | 421 |

[Rescoring](results/large.csv) both package fits with an 11³ product
gave log likelihoods of −5646.967370 and −5646.967371. The largest
relative change among smoothing parameters was 4.59e-6. Relative
Frobenius change in fitted log-ratio covariance was 1.21e-6. The common
SD was 0.276553 for both. The [stage 8b prototype](../stage8b/results/large.csv)
and the package grid gave the same fitted log likelihood to ten decimal places.

These are single process measurements under different background loads.
The stage 8c fit overlapped other benchmarks and checks. It also checked
the independent-logit integration at higher order, whereas the prototype
held that order fixed. The difference in peak resident memory cannot
be attributed entirely to the batching change.

## Memory and numerical checks

The nested grid is constructed once per family. For likelihoods and
first derivatives the package limits the nominal number of shifted
logits per batch to 131,072. In the [allocation profiles](results/profile.csv)
the largest individual allocation for shifting logits at level 4 fell
from 7.14 to 0.95 MiB, and at level 5 from 7.51 to 0.94 MiB.
The allocated totals count R allocations of at least 64 KiB. They
measure cumulative allocation, distinct from peak resident memory.

The [profile](profile.R) compares the package with the stage 8b R
adapter at identical parameters. The maximum absolute difference in
values and first derivatives over all rows was 3.20e-14. For Hessians
and packed third derivatives on rows 38, 71 and 27 it was 1.14e-12.

For large conditional derivative arrays the package splits the nodes
into slices of one sign, adding positive contributions first. This
avoids taking logarithms of negative partial masses. On [one sample with
70 categories](results/wide.csv), level 5 used 459 MiB in slices versus
514 MiB whole, and took 2.16 s versus 1.76 s. The [largest absolute
change](results/slicing.csv) through third order was 4.04e-13.
This 70-category measurement excludes fitting and neighbourhood deletion.

## Smoothness selection

The [small study](fits.R) fits six categories, 48 samples, one smooth
and fixed zero independent SD. It uses the same reference category
and predictors across all four rules. All [16 fits](results/fits.csv)
converged. Relative changes in smoothing parameters below are absolute
values against an independently optimised 11³ product per method.

| Method | Product 7 | Nested 4 | Nested 5 |
|---|---:|---:|---:|
| REML, BFGS | 1.01e-5 | 1.30e-6 | 1.64e-6 |
| REML, EFS | 4.43e-7 | 5.95e-7 | 6.20e-8 |
| NCV | 1.26e-4 | 6.64e-6 | 3.04e-5 |
| QNCV | 1.23e-4 | 8.26e-6 | 3.10e-5 |

At 30 categories the [worker](evaluate.R) evaluates one gradient at the
stage 8a EFS solution. It holds the penalised system and coefficient
directions fixed to isolate the integration change. The [REML
evaluation](results/reml.csv) computes the likelihood and traces for
29 smoothing parameters. [NCV and QNCV](results/cv.csv) each use all
35 neighbourhoods, deleting three whole compositions together and
predicting in reverse order within each group. They include the
neighbourhood solves. No third derivatives were reused with the
default 33-row blocks and 64 MiB cache budget for this model.

| Method | Product 7 (s) | Nested 4 (s) | Nested 5 (s) | Largest change, nested 4 vs product 7 |
|---|---:|---:|---:|---:|
| REML traces | 5.00 | 4.37 | 7.62 | 6.22e-6 |
| NCV gradient | 27.85 | 23.88 | 38.77 | 2.20e-5 |
| QNCV gradient | 25.56 | 23.37 | 45.91 | 2.49e-5 |

Peak resident memory for NCV was 599 MiB for product 7 and 570 MiB
for nested 4. For QNCV the figures were 567 and 569 MiB. The [secondary
tests](../../secondary-tests/test-multinomial-logistic-normal-sparse.R)
also exercise retained and regenerated derivatives, held-out joint
masses, the QNCV expansion, response means, score reporting and gratia
diagnostics.

## Reproduction

Run from the package root with the stage 8c OpenMP build of inlaws
installed. The measurements used arm64 macOS, R 4.6.2 and mgcv 1.9-5.
The scripts are excluded from source builds. The large fits use four
threads. The fixed evaluations and wide derivative checks use two
threads. Use GNU time with `flag=-v` on Linux. Profiling needs an R
build with `capabilities("profmem")`.

```sh
s=tools/benchmark-mln/stage8c
b=$(mktemp -d)
flag=-l
export LC_ALL=C OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for rule in product nested4; do
  /usr/bin/time "$flag" Rscript --vanilla "$s/large.R" "$b/$rule.rds" 4 "$rule" > "$b/$rule.log" 2>&1
done
Rscript --vanilla tools/benchmark-mln/stage8b/compare-large.R \
  "$b/product.rds" "$b/nested4.rds" "$b" "$b/product.log" "$b/nested4.log"
for method in reml ncv qncv; do
  for rule in product nested4 nested5; do
    key="$b/$method-$rule"
    /usr/bin/time "$flag" Rscript --vanilla "$s/evaluate.R" 2 "$b/product.rds" \
      "$method" "$key.rds" "$rule" > "$key.log" 2>&1
  done
done
for rule in product nested4 nested5 whole5; do
  key="$b/wide-$rule"
  /usr/bin/time "$flag" Rscript --vanilla "$s/wide.R" "$rule" "$key.rds" > "$key.log" 2>&1
done
Rscript --vanilla "$s/collect.R" "$b" "$b"
Rscript --vanilla "$s/profile.R" "$b/product.rds" "$b"
Rscript --vanilla "$s/fits.R" "$b"
Rscript --vanilla "$s/report.R" "$b" "$b/stage8c.html"
```

To explore the archived results without rerunning the fits, run
`Rscript --vanilla tools/benchmark-mln/stage8c/report.R tools/benchmark-mln/stage8c/results stage8c.html`.
