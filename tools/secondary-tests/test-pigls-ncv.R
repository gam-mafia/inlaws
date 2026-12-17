source("helpers-count-selection.R", local = TRUE)

# Estimate smooths for log mean and log theta in a Poisson-inverse Gaussian
# model. Varying theta makes the excess variance depend on both predictors.
dat <- count_ncv_data(pigls(), n = 450L, intercept = -0.3, slope = 1.5)
check_count_selection(dat, pigls)
check_count_derivatives(dat, pigls())
