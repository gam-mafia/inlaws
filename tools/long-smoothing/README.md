# Why does cross-validation sometimes smooth away the curve?

Inlaws · Long-format multinomial study · 400 data sets per setting · R 4.6.2 · mgcv 1.9-5

**The observed test counts were too variable to distinguish the curve from a line reliably.**
With strong extra variation in category c, exact leave-one-composition-out
cross-validation chose an almost linear log ratio in 128 of 400 data sets.
Keeping the same deleted-data fits and scoring them against the expected
counts reduced this to 22. All 99 near-linear choices made by native NCV
were also made by exact refits.

## What directional overdispersion means

At a given x the mean composition is (a, b, c). First let the share of c
rise or fall at random between samples. If c gains ten percentage points,
a and b together give up ten points in proportion to their original shares.
Their underlying a to b ratio stays fixed. Then draw the counts from a
multinomial. The observed a to b split still has ordinary sampling noise.

The extra variation is *directional* because it moves the underlying
composition along a single line at each x. Here the smooth itself changes
c relative to a and b. Random variation in that direction can conceal the
very change we are trying to estimate. Moving b instead preserves the
underlying c to a ratio, providing a useful control.

For focal share p, draw a new share from Beta(1.5p, 1.5(1 − p)) and
rescale the remainder. The original mean is preserved. By total variance,
the focal count variance is the multinomial variance times
**1 + (N − 1) / 2.5**, or **24.6** at N = 60. The sample proportion has
the same variance as a binomial proportion based on about 2.44 independent
trials. This equivalence concerns one variance. The other contrasts retain
different amounts of information.

## What the selectors choose

Two unpenalised category effects and the linear component of the smooth
give a total of three effective degrees of freedom (EDF) at the linear
limit. We call a fit near-linear when total EDF is below 3.05. This refers
to log(c/a). The probability difference c minus a can still have curvature.

| Selection rule in the c scenario | Near-linear out of 400 | Loss | RMSE of probabilities | RMSE of c minus a | Coverage |
|:--|--:|--:|--:|--:|--:|
| Native NCV | 99 | 1.038 | 0.0581 | 0.1248 | 85.4% |
| Native QNCV | 99 | 1.038 | 0.0581 | 0.1248 | 85.4% |
| Native REML | 0 | 1.278 | 0.0628 | 0.1351 | 90.7% |
| Profiled NCV | 123 | 1.064 | 0.0588 | 0.1264 | 84.0% |
| Profiled QNCV | 123 | 1.063 | 0.0588 | 0.1264 | 84.0% |
| Exact deletion refits | 128 | 1.065 | 0.0589 | 0.1266 | 83.8% |
| Expected score of deletion refits | 22 | 0.752 | 0.0499 | 0.1071 | 93.2% |
| Fixed penalty from independent simulations | 0 | 0.824 | 0.0519 | 0.1114 | 93.8% |
| Full-data oracle | 23 | 0.748 | 0.0498 | 0.1068 | 93.4% |

Lower loss and root mean squared error (RMSE) are better. For this table
we apply **the same probability-scale whole-group jackknife at each chosen
penalty**, conditioning on that penalty. Coverage is for pointwise 95%
intervals for the mean difference p(c) − p(a), averaged over the 61 sites
and then over data sets. The REML row uses this common calculation for the
comparison. Native REML intervals are described below.

**Which part of NCV matters?** Changing only the search for the minimum
of the one-step NCV criterion added 24 near-linear fits. Changing from
that search to exact deletion refits added five more. The latter changed
mean loss by +0.0013 with paired Monte Carlo standard error (MCSE) 0.0033.
Relative to native NCV, exact CV increased loss by 0.0265 (MCSE 0.0068).
Native optimisation sometimes stopped at a more flexible solution with
a higher NCV score. In these data that often helped prediction.

**What if the test counts were less noisy?** For each omitted composition
and penalty we kept the converged fit unchanged and calculated its expected
score at the known mean. Only seven of the 128 near-linear decisions
persisted, and 15 other data sets became near-linear. This change in
scoring reduced mean loss by 0.3130 (MCSE 0.0198). The full-data oracle
chooses the penalty that predicts the true mean best for each realised
training set. Its results are close to those of the expected deletion score.

**Is a line sometimes preferable?** Yes. Compare just two prespecified
candidates, the near-linear limit and a fixed penalty of 244.69 chosen on
400 independent simulated training sets. Exact CV preferred the line in
168 data sets. The line gave lower true loss in 48, with just 24 data sets
in common. The average CV difference favoured the fixed penalty by 0.335
nats per composition, but its between-data-set standard deviation was
0.910. The corresponding mean true advantage was 0.385. Across the 128
near-linear fits selected by exact CV over the full penalty range, the
fixed penalty improved prediction in 120. The fixed penalty and both
truth-based criteria are simulation benchmarks. Their values depend on
this design, penalty scaling and generating curve.

## How this affects the intervals

With the package's probability-scale jackknife **including smoothing
uncertainty**, NCV coverage was 85.55% (MCSE 0.73 percentage points).
It was 72.88% in the 99 near-linear fits and 89.72% in the other 301.
The near-linear fits had narrower intervals and larger errors.
At x = 0.25, the true contrast was 0.200 and the average estimate across
those 99 fits was 0.045. The independently chosen fixed penalty gave
0.095 on the same data. The split into subsets is descriptive because it
conditions on a choice made using the outcomes.

Native QNCV coverage was 85.55%. The multinomial REML fit tended to
follow the noise, with median EDF 6.84 out of 7. Its native model-based
intervals covered only 30.79% and had mean width 0.106. At those same
REML penalties the common jackknife table gives mean width 0.524.
This illustrates why the choice of interval and the choice of curve
need separate comparisons.

| Variation between samples | NCV near-linear | Exact CV near-linear | NCV loss | Exact CV loss | Native NCV coverage |
|:--|--:|--:|--:|--:|--:|
| Multinomial sampling only | 0 | 0 | 0.0556 | 0.0556 | 94.48% |
| Extra variation in b | 1 | 3 | 0.4136 | 0.4151 | 94.86% |
| Extra variation in c | 99 | 128 | 1.0384 | 1.0649 | 85.55% |

## How much does the likelihood matter?

In this c scenario, the beta-binomial count of c and a binomial split of
the remaining count between b and a give the exact generating likelihood.
A separate intercept estimates the constant beta precision. The b to a
split has no smooth, so its score is constant over candidate penalties.

| Beta-binomial fit for c | Near-linear | Loss | RMSE of c minus a | Coverage |
|:--|--:|--:|--:|--:|
| NCV, estimated precision | 96 | 0.847 | 0.1146 | 88.95% |
| REML, estimated precision | 141 | 0.906 | 0.1186 | 85.25% |
| Laplace REML, known precision | 147 | 0.869 | 0.1170 | 81.98% |

The estimated-precision NCV fit improved loss by 0.1914 (MCSE 0.0209)
relative to multinomial NCV. Its median estimated precision was 1.606
with truth 1.5. Coverage was 71.09% on the 96 near-linear fits and 94.59%
on the remaining fits. These intervals include model-based uncertainty in
the split and in the fitted c share. Estimated-precision fits include
smoothing uncertainty, while known-precision intervals condition on the
chosen penalty. Coverage changes therefore combine the effects of fitting
and covariance estimation. The factorisation is specific to the c scenario.

## What would help with this sampling design?

| Independent compositions | Counts each | Total counts | Exact CV near-linear | RMSE of c minus a | Common coverage |
|--:|--:|--:|--:|--:|--:|
| 61 | 60 | 3,660 | 128 | 0.1266 | 83.8% |
| 122 | 60 | 7,320 | 54 | 0.0897 | 88.2% |
| 61 | 240 | 14,640 | 116 | 0.1234 | 84.0% |
| 244 | 60 | 14,640 | 4 | 0.0643 | 92.1% |

Each row uses 400 independent data sets. At a fixed total of 14,640
counts, spreading them over more independent compositions roughly
halved the contrast RMSE. The additional compositions also give denser
coverage of x over the same range. Deep counts estimate a sample's own
share more accurately, while the between-sample variation remains.
The experiment assumes independent samples, equal totals within a setting
and no temporal dependence. The count budgets exclude sample collection
costs. A time series with correlated layers needs its own study.

**Recommendation.** Keep the current NCV implementation. For a practical
next experiment, compare regularisation of the smoothing parameter with a
likelihood that represents the relevant extra variation. Include truly
linear curves, weaker signals and several dispersion strengths to quantify
the cost of retaining spurious curvature. The simulation gives no general
basis for fixing the penalty at 244.69 or imposing a minimum EDF.

## Methods and checks

- The generator in `tools/long-jackknife-study.R` uses relative odds
  1, exp(−0.1) and exp(−0.25 + 0.8 f(x)), where f is the natural cubic
  interpolant of sin(2πx) at six equally spaced knots. The long model uses
  those knots and a point constraint at x = 0.5. The true curve is in the
  fitted space. Main scenario seeds are 202701, 202702 and 202709. The
  independent penalty simulations add 100000 to each seed.
- For each complete held-out count vector, score its joint multinomial mass
  once. With q = p(c) and r = p(b) / (1 − q), the joint mass factors into
  a binomial for c and another for b given the remaining total. The c
  intercept absorbs the change of reference. The pooled estimate of r
  excludes the held-out sample. The solver refits the six coefficients for
  q to convergence at the same penalty and on the same design for each
  deletion. The one-step comparison uses the original logit coordinates.
- NCV scores the one-step predictions. QNCV uses the quadratic expansion
  of the log likelihood. Profile searches include zero penalty, a log
  penalty grid and a near-linear endpoint at exp(25). Each sampled local
  minimum is refined numerically. A fourfold finer grid in the c scenario
  changed no near-linear decisions for profiled NCV, exact CV or the
  full-data oracle. Exact refers to converged deletion fits. The search
  over penalties remains numerical.
- Loss is the expected excess negative log mass of a new composition at
  the same x, averaged over the design. For true mean p and fitted mean
  q it equals N times the sum over categories of p log(p/q), in nats.
  This follows by taking the expectation of the counts in the multinomial
  log score. It uses the same working score for every fitted mean, including
  the beta-binomial fits. It assesses mean prediction. It cannot establish
  calibration of a full overdispersed predictive distribution.
- Against 549 direct Inlaws deletion refits, the maximum discrepancy in
  held-out probability was 6.58 × 10⁻⁹ and in joint negative log mass
  at most 7.19 × 10⁻⁷. Fixed-penalty jackknife interval half-widths
  agreed within 2.1 × 10⁻¹⁰. The accelerated full fits reproduced native
  losses within 10⁻⁷ and NCV and QNCV scores within 10⁻⁶.
- All 3,600 native multinomial fits returned finite results. In the c
  setting 389 NCV, 388 QNCV and 394 REML fits had no warnings and full
  outer convergence. Of 400 fits per method, 14 beta-binomial NCV
  fits and 12 beta-binomial REML fits gave inner-step warnings. All
  beta-binomial fits had full outer convergence. Excluding flagged pairs
  left the conclusions unchanged.
  The exact CV minus native NCV loss difference was +0.0260 on 389
  clean pairs. The beta-binomial NCV improvement was 0.1979 on 375.
  MCSEs use independent data sets as units, with paired differences
  where selectors use the same responses.

## Reproduce the study

Run from the Inlaws checkout containing these scripts. The reference
package code is commit `0bf7105`. The runner loads the checkout with
`pkgload` and uses `mgcv`. Plotting uses `ggplot2`, `patchwork` and `ragg`.

```sh
Rscript --vanilla tools/long-smoothing/run.R /tmp/inlaws-smoothing 400 3
```

Arguments give the output directory, number of data sets per setting and
number of workers. Use a fresh directory. One worker also works, and is
used on Windows. The driver runs direct refits and verification first, then
the native fits, profile searches, expected-score experiment, likelihood
benchmark, sampling comparison, summaries and figure.

Start with `summary.csv`, `comparisons.csv`, `selection.csv`, `sampling.csv`
and `selection.png`. In the summary, `_common` uses the common conditional
jackknife and `_native` uses the fitted model's covariance including
smoothing uncertainty. The `*-values.csv` files give individual fits,
`*-curves.csv` the sampled profiles and `*-risk.csv` the independent
penalty searches. `verification-errors.csv` and `fit-status.csv` record
checks. See `native.csv` and `bb.csv` for individual warnings.
