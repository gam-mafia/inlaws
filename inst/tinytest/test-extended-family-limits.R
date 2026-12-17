source("helpers.R", local = TRUE)
source("helpers-extended-limits.R", local = TRUE)

# Treat convergence warnings as failures even if the fit reports success.
options(warn = 2)

# With dispersion one, both count families reduce to Poisson. Binning
# 90 distinct covariate values into 30 bins exercises discrete BAM while
# keeping the fitted-mean and likelihood comparisons inexpensive.
counts <- extended_poisson_data()
check_bam_limit(counts, "fREML", discrete = 30)

# Fit uncensored observations in blocks by REML. Compare cgamma() with
# Gamma and clognormal() with a Gaussian GAM for log(Y).
check_uncensored_limits("REML")
