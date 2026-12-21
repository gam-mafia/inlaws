# Stage 8e. Faster null deviance

Computing the null deviance generally requires a separate fit. With residual
factors the intercept-only model still estimates all free loadings.
Stage 8d used scaled BFGS at the requested quadrature order throughout.
Stage 8e initialises the same optimisation with a small positive product
rule if it has at most half as many factor points as the requested rule.
The pilot uses five points for a single factor or three per axis for
several factors and up to nine per independent-logit integral.

The final refinement uses the requested rule. It reuses the full
observed information at the pilot solution for up to five updates.
The family restarts BFGS from the original start on failure, including
an ill-conditioned information matrix, a large or downhill step or a
failure to meet the score tolerance. See the [mathematical notes](../../../inst/maths/multinomial-logistic-normal.md#null-deviance)
for the convergence criterion.

The original offsets, case weights, SD groups, reference and anchors
are retained. The null fit uses unpenalised log SD intercepts even with
partial pooling in the GAM. When only multinomial sampling remains and
all offsets are zero, weighted pooled counts give the optimum directly.
The fitting criteria, reported likelihood, joint predictions and
automatic integration check remain unchanged.

## Complete EFS fit

The [complete fit](whole.R) repeats the [stage 8d experiment](../stage8d/dispersion.R)
with 54 samples, eight categories, four factors, one smooth, one
estimated common SD and level 5. Both runs used two threads.

| Phase | 8d | 8e |
|:---|---:|---:|
| Main fit (s) | 122.570 | 141.237 |
| Null fit (s) | 93.976 | 8.719 |
| Integration check (s) | 23.308 | 21.332 |
| Total (s) | 239.854 | 171.288 |
| Peak resident memory (MiB) | 437.4 | 500.6 |

The coefficients, smoothing parameter and fitted deviance were
identical. The absolute change in null deviance was 2.47e-9.
[Results](results/whole.csv) include total process peak memory.
The main fit and automatic integration check execute the same code in
both versions. Time differences in those phases reflect run variability.

## Isolated null calculations

[One-thread measurements](results/null.csv) use the same starting
information in each version. The 54-row cases estimate a common SD
with r + 4 categories. The 105-row cases have 30 categories, fixed zero
independent SD and the [stage 8d generating model](../stage8d/community.R).
Both use level 5 for three or more factors except for an explicit
three-factor product check.

| Case | Factors | Full calls, 8d → 8e | 8d (s) | 8e (s) | Speedup | Peak MiB, 8d → 8e |
|:---|---:|---:|---:|---:|---:|---:|
| mixed0 | 0 | 13 → 13 | 0.025 | 0.025 | 1.00× | 199.9 → 199.6 |
| mixed1 | 1 | 29 → 2 | 0.587 | 0.194 | 3.03× | 247.5 → 255.0 |
| mixed2 | 2 | 23 → 2 | 2.654 | 0.819 | 3.24× | 262.4 → 253.2 |
| mixed3 | 3 | 27 → 2 | 33.213 | 4.041 | 8.22× | 276.3 → 297.6 |
| mixed4 | 4 | 32 → 2 | 153.228 | 16.578 | 9.24× | 309.3 → 317.6 |
| mixed5 | 5 | 44 → 3 | 572.991 | 59.953 | 9.56× | 347.5 → 321.4 |
| product3 | 3 | 27 → 2 | 23.089 | 3.275 | 7.05× | 271.2 → 291.3 |
| large4 | 4 | 88 → 3 | 59.605 | 8.466 | 7.04× | 512.3 → 478.0 |
| large5 | 5 | 87 → 4 | 139.550 | 22.109 | 6.31× | 599.6 → 518.4 |

Full calls include evaluations of the requested likelihood and its
derivatives, excluding conditional calculations used to locate the
integration nodes. [The counter](one.R) wraps only the top-level calls
in private copies of the null functions. The largest absolute change in
null deviance was 2.29e-7 across these nine cases. Speed ratios refer
to the isolated null calculation only.

During null fitting the family transforms nodes one batch at a time
and limits the size of temporary matrices for pilot scores.
For five factors and 30 categories a separate comparison of this
change measured 772 MiB before and 603 MiB after with identical null
deviance. The peak includes the R process, compiled code and garbage
collection. Memory can still increase in individual runs.

## Difficult cases

The [stress cases](stress.R) cover 54 simulated data sets of 38 rows
each, one to three factors, low totals, strong and weak associations,
fixed or estimated independent SD, a non-default reference, a varying
offset, and zero and fractional weights. In [the results](results/stress.csv)
`refined` identifies fits that accepted the full-rule refinement.

Refinement succeeded in 37 cases, taking 23.8 s in total compared
with 84.9 s in stage 8d. The other 17 fits needed the original BFGS
optimisation after trying the pilot. Those cases took 84.6 s in total
compared with 63.1 s in stage 8d. Across all 54 cases, the maximum
absolute change in null deviance was 6.11e-6 and the maximum relative
change was 6.23e-9.

Even a converged likelihood can have different local optima. These
numerical checks cover the simulations above. In particular, changing
the pilot cannot resolve weak statistical identification of factors.

## Reproduction

Run from the stage 8e package root with the stage 8d commit `941e821` and stage
8e installed in separate library directories. Set `LIB8D` and `LIB8E`
to those directories. The scripts use R 4.6.2, mgcv 1.9-5 and macOS
`time -l` for peak resident bytes. Runs here used Apple silicon and
OpenMP. These are single runs with overlapping checks and benchmarks.

```sh
b=tools/benchmark-mln/stage8e
out=$(mktemp -d)
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
for tag in old final; do
  if test "$tag" = old; then export R_LIBS="$LIB8D"; else export R_LIBS="$LIB8E"; fi
  for s in mixed0 mixed1 mixed2 mixed3 mixed4 mixed5 product3 large4 large5; do
    key="$out/$s-$tag"
    /usr/bin/time -l Rscript --vanilla "$b/one.R" "$b" "$s" "$key" > "$key.log" 2>&1
  done
  key="$out/whole-$tag"
  /usr/bin/time -l Rscript --vanilla "$b/whole.R" "$b" 4 "$key" > "$key.log" 2>&1
  Rscript --vanilla "$b/stress.R" "$out" "$tag"
done
Rscript --vanilla "$b/collect.R" "$out" "$out/results"
```
