directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-clognormal.R"), local = TRUE)

dat <- clognormalls_data()

# Select the smoothing parameters of both predictors by leave-one-out
# NCV, using a distinct offset for each smooth. Check the fitted likelihood
# against observed-data probabilities under all four censoring patterns.
loo <- gam(
  clognormalls_model, data = dat, family = clognormalls(), method = "NCV"
)
check_clognormalls_fit(loo, dat$y, "NCV", "leave-one-out")

# Deleting four rows at a time and predicting in reverse order requires
# the likelihood to subset the response and both censoring limits together.
grouped <- gam(
  clognormalls_model, data = dat, family = clognormalls(), method = "NCV",
  nei = clognormalls_neighbours(nrow(dat))
)
check_clognormalls_fit(grouped, dat$y, "NCV", "reordered groups of four")
