# Stage 3 protocol for estimated smoothing parameters

Use the correctly specified fixed designs and synthetic counts of Stage 2.
Compare REML, NCV and QNCV using mgcv's default BFGS selection in both
long families. Use 2,000 independent data sets per family and design,
with identical replicates for all methods. Keep 60 trials per group.
The Dirichlet–multinomial estimates a common log concentration with
true value log(12). Do not alter the smoothing criteria or regularise
the estimates.

1. Repeat the curved one-smooth model with 61 and 241 compositions.
   Use the same seeds as Stage 2 so fixed and selected fits can be paired.
2. At 61 compositions add a second, independently penalised smooth on
   log(b/a) interpolating 0.4 cos(2πx), with intercept −0.1 before centring.
   Log(c/a) retains the original curve. Both are exactly representable.

Primary outcome is pointwise 95% normal interval coverage of log(c/a),
averaged over the fixed grid separately for each replicate. Retain
sitewise results. Examine log(b/a) in the two-smooth model, p(c),
p(c) − p(a), log concentration, and recovery of the anchored smooths.
Estimate bias, sampling SD, RMSE, estimated SE and interval width.
Estimate mean squared error for all three fitted mean probabilities.
Keep average pointwise coverage distinct from simultaneous coverage.

Use the default model covariance and its smoothing uncertainty correction
for each selection method. For NCV and QNCV also compare raw one-step
whole-composition jackknife and both corrected jackknife scales, with and
without smoothing uncertainty for the corrected versions. Check reconstructed
covariances against separate ordinary fits. Record errors, warnings,
convergence flags, separation, unavailable covariance, estimated smoothing
parameters and effective degrees of freedom. Retain all usable results and
check sensitivity to flagged fits. Estimate uncertainty and paired differences
using independent data sets, never individual rows or grid points.
Inspect numerical extremes and investigate material departures from the
fixed-penalty benchmark. No selection method is presumed preferable.
