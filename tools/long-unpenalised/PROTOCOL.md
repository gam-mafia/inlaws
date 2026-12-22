# Stage 1 protocol

The primary targets are the unpenalised log-odds and log-concentration
coefficients of multinomial_long and dirmult_long. Assess the usual
observed-information covariance from vcov() with no smoothing parameters,
jackknife correction or estimated loadings. Use a fixed covariate design
and independent samples. Fit the same likelihood that generated each data set.

Use 2,000 independent draws per setting at 31, 121 and 481 samples.
The four designs are intercept only, linear log odds, two covariates with
unequal totals, and the same two covariates with an uncommon category.
Dirichlet-multinomial concentration is constant in the first two designs
and varies log-linearly in the last two. Estimate it jointly in every case.
If small-sample concentration or rare-category behaviour is ambiguous,
extend selected cells to 5,000 draws using the same seeds and report why.

Check coefficient bias, empirical SD, RMSE, average estimated variance
against empirical covariance (including off-diagonal terms), standardised
error mean, SD and tails, and two-sided normal interval coverage at 90%,
95% and 99%. Report Monte Carlo errors using independent data sets.
Inspect log concentration and its transformation, the category
probabilities and their differences at fixed covariate values.
Record errors, warnings, boundary or non-identification signals and the
fraction of usable fits. Keep finite fits visible and repeat summaries
after removing flags. Do not silently drop difficult data sets.

Under increasing information expect bias to diminish relative to sampling
error, empirical and model-based uncertainty to agree, and coverage to
approach nominal. Investigate discrepancies exceeding two Monte Carlo SEs
or large changes after excluding flagged results as patterns across settings.
Individual cells are descriptive, without multiple-testing claims.
Check independent maximum likelihood solutions on a fixed subset,
and compare closed-form multinomial intercepts where defined. Test small
count supports exhaustively for mass, score and information identities.
Separate discrepancies in optimisation or derivatives from the limits
of finite-sample Wald inference. Keep regularisation and misspecification
outside this study.
