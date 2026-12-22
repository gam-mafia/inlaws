# Fixed smoothing and long-format calibration

Stage 2 studies the bias and sampling variation of penalised estimators
for `multinomial_long()` and `dirmult_long()` under correct specification.
See [PROTOCOL.md](PROTOCOL.md) for the study plan.

## Running the experiment

From the Inlaws checkout with mgcv and pkgload installed, use a fresh
output directory. The plot uses ggplot2, patchwork and ragg.

```sh
Rscript --vanilla tools/long-fixed-penalty/verify-oracle.R
Rscript --vanilla tools/long-fixed-penalty/fit.R /tmp/inlaws-fixed 2000 6
Rscript --vanilla tools/long-fixed-penalty/summary.R /tmp/inlaws-fixed
Rscript --vanilla tools/long-fixed-penalty/linearise.R /tmp/inlaws-fixed
Rscript --vanilla tools/long-fixed-penalty/plot.R /tmp/inlaws-fixed
```

The last two fitting arguments give the number of replicates and workers.
Use 10 and 1 for a short run. Windows uses a single worker. Counts are
drawn sequentially before the fits, so the seeds work across worker counts.
The same data are used for each penalty within a design. The 14 settings
give 28,000 fits from 12,000 independent data sets in the full experiment.

## Design

The probabilities are proportional to 1, exp(−0.1) and exp(−0.25 + 0.8 f(x)).
The covariate is equally spaced from zero to one. The curve interpolates
sin(2πx) with a natural cubic spline at six equally spaced knots. The
control uses f(x) = x − 0.5. Both are exactly in the fitted basis with a
point constraint at 0.5 and a category intercept. Each group has 60
trials. In the Dirichlet–multinomial, the true concentration is 12 and a
separate intercept estimates its logarithm in every fit.

Let S be the embedded penalty matrix from the original mgcv design and
P = λS. Compute I, the unpenalised expected information at the generating
coefficients for the curved design with 61 groups. Set the two positive
values of λ by solving for trace((I + P)⁻¹ I) equal to the null dimension
plus three or one. Reuse these values at 241 groups and the larger value
in the straight-line control. For the unpenalised reference, `gam(G = ...,
sp = 0)` uses exp(−30) in mgcv 1.9-5. The script checks the effective
multiplier and verifies that there are no free smoothing parameters.

## Reference calculation

`oracle.R` solves the population penalised score equation
E[score(b*)] = P b*. The expectation is under the generating model at the
fixed covariates. It uses exact multinomial moments or enumerates all
1,891 triples via two successive beta-binomial masses. Marginal count
weights suffice for the expected derivatives of the log rising factorials.
For the score variance, use the whole composition. Centre each group's
score about its own expectation before summing covariance matrices.
The group expectations can be nonzero at b*.

Write H for the expected negative Hessian at b*, B for the sum of those
score covariance matrices and A = H + P. The first-order sampling
covariance about b* is A⁻¹ B A⁻¹. H and B agree at the unpenalised truth.
They may differ under shrinkage. `verify-oracle.R` compares the expected
score, negative Hessian and score covariance away from truth with the
family callbacks over the full support weighted by direct joint masses.

`fit.R` checks the penalised score, `Vp` against the inverse penalised
observed information, and `Ve` against `Vp` times the observed information
times `Vp`. These are the Bayesian and frequentist covariances returned by
`vcov()` and `vcov(..., freq = TRUE)` at fixed smoothing parameters.
The study skips a separate post-fit null-deviance optimisation for
Dirichlet–multinomial fits. It compares a standard fit and public
probability predictions and standard errors on the first replicate of
every setting. The installed regression test in
`inst/tinytest/test-long-fixed-penalty.R` checks both covariances against
a finite-difference Hessian computed from an independent likelihood.

## Outputs

- `fits_*.rds` stores the reference, seeds, estimates and both covariance
  matrices. `flags.csv` and `status.csv` record fit failures, warnings,
  separation, remaining Newton steps and absolute covariance and EDF
  discrepancies. The mean fitted EDF uses trace(identity − Vp P).
  Summaries use all finite fits. Review the flags before interpretation.
- `coefficients.csv` and `covariance.csv` retain the individual terms and
  the upper triangle of the covariance matrices. The latter includes
  Monte Carlo SEs estimated from replicate cross-products.
- `summary.csv` reports root mean squared bias, population displacement,
  residual bias, prediction error and SD. Ratios divide the root mean
  of the respective variances by the root mean empirical variance.
  Their Monte Carlo SEs use paired first-order propagation.
- `intervals.csv` averages pointwise 95% normal interval coverage over
  sites and computes Monte Carlo SEs across independent data sets. The
  paired gap is coverage of the population penalised target minus coverage
  of the generating truth using the same intervals. This is a diagnostic
  comparison. It does not construct an interval corrected for bias.
- `linearise.R` is a follow-up check. It replays every draw and computes
  its first-order coefficient change, A⁻¹ times the centred score at b*.
  Its population covariance is the reference sampling covariance. The
  `paired` column of `paired.csv` subtracts the empirical covariance of
  these changes from the empirical covariance of the actual fits. This
  isolates finite-sample differences with less Monte Carlo noise. The
  log_ca diagonal is the average pointwise variance over the grid.
- `points.csv` and `coverage.csv` show results by location. Targets are
  log(p_c/p_a), p_c, p_c − p_a and, where relevant, log concentration.
  Probability intervals use the delta method. `fixed.png` illustrates the
  61-group curved designs. No simultaneous coverage is claimed.
