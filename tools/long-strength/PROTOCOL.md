# Two smooths with 241 groups

Follow up the 61-group two-smooth Dirichlet–multinomial experiment in
Stage 3. Use three categories, 60 trials per group and true concentration
12. Retain the six knots, point constraints, category intercepts and
generating log(c/a) curve. Multiply the cosine spline in log(b/a) by
0.1, 0.2, 0.4 (the earlier design), or 0.6. The 0.2 design halves the
amplitude while roughly quadrupling the number of groups relative to
the original study, giving a rough comparison at similar signal strength.
All curves are exactly representable. Keep both penalties free.

Use 1,000 independent replicates per amplitude with separate seeds.
Pair all fits on the same counts within a replicate. Compare a known
concentration of 12 with joint estimation of a common log concentration.
Select both smoothing parameters afresh in each fit by REML, NCV
and QNCV, deleting one complete composition per neighbourhood.
Keep the package likelihood and the selection criteria unchanged.

Primary outcomes are average pointwise 95% model interval coverage of
log(b/a) including smoothing parameter uncertainty, and its paired
change on estimating concentration. Report all selectors. Calculate
Monte Carlo SEs from independent replicates and within-replicate
differences, treating the entire curve as one unit. Do not select or
discard fits by their coverage. Include sitewise results and distinguish
the full log ratio from its smooth relative to x = 0.5. Omit the
constrained zero for smooth-only intervals.

Inspect bias, sampling SD, estimated SE, width, RMSE, changes in penalty
and effective degrees of freedom, and the frequency of nearly linear
fits (smooth EDF below 1.05). Include conditional intervals, both
corrected whole-group jackknife scales, the stronger log ratio, mean
probabilities and their differences, and log concentration when
estimated. Compare the original-amplitude fit with the 61-group Stage 3
results as independent samples. Check fitting warnings, separation,
outer convergence, unavailable uncertainty and sensitivity to excluding
flagged pairs. Check the known-concentration setup against independent
likelihood calculations and finite differences before interpreting it.
