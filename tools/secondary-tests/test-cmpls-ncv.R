source("helpers-count-selection.R", local = TRUE)

# Estimate smooths for log mean and log nu in the Conway-Maxwell-Poisson
# model. Varying nu changes the weighting of large counts in both criteria.
dat <- count_ncv_data(cmpls(), n = 90L, intercept = 0.3, slope = 0.6)
check_count_selection(dat, cmpls)
check_count_derivatives(dat, cmpls())
