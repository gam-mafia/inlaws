# Fixed-penalty validation protocol

Use the multinomial and Dirichlet–multinomial likelihoods that generate
the data. Fit a single numeric-by cubic regression spline with six fixed
knots. Its underlying curve is exactly representable. Estimate constant
log concentration jointly for the Dirichlet–multinomial. Use no estimated
loadings, smoothing selection, jackknife or additional regularisation.

For each family simulate 2,000 independent data sets at each of 61 and
241 groups on a fixed grid, with 60 trials per group. Pair the counts at
three fixed penalties. Use an effectively unpenalised fit and two levels
chosen from expected information at the 61-group truth to retain three
and one of the four penalised degrees of freedom. Hold those numerical
penalties fixed at 241 groups. Include a linear null-space control at
61 groups under the stronger penalty, also with 2,000 data sets.

Before simulation compute the population penalised target and a
first-order sampling covariance using the expected Hessian and the
sum of within-group score covariances at that target. Check the
information identity at the truth. Compare the observed sampling
covariance with the population approximation, the average reported
frequentist covariance and the average reported Bayesian covariance.
Check the penalty, stationarity and covariance equations against mgcv.

Primary endpoint is mean pointwise 95% coverage of the c versus a log
odds over the design. Evaluate the identical intervals against the true
curve and against the population penalised target. Report the paired
difference to quantify how much coverage changes with the target.
Also assess the mean probability of c, the probability difference c
minus a and log concentration. Compare bias, sampling SD, model SE and
RMSE, looking for remaining finite-sample error and location effects.
Use independent data sets for Monte Carlo uncertainty, retaining the
dependence across sites. Record failures, separation and warnings.
These are calibration experiments for fixed truths, not a simultaneous
coverage test or an assessment of smoothing parameter selection.
