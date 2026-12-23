source("helpers.R", local = TRUE)
source("helpers-gamlss-ncv.R", local = TRUE)

dat <- gamlss_data()

# Beta-binomial regression encodes the response as successes and failures.
# Every neighbourhood must preserve the correct number of trials per row.
dat$y <- cbind(dat$success, dat$failure)
counts <- gam(
  gamlss_model, family = beta_binomial(), data = dat, method = "REML"
)
check_gamlss_gradient(counts, dat, "betabinomial")
check_gamlss_selection(beta_binomial, dat, "betabinomial")

# A two-part Dirichlet model also has a matrix response, but both columns
# are proportions and sum to one. Check the same derivatives and smoothing
# selection with a continuous composition in place of trial counts.
dat$y <- cbind(1 - dat$proportion, dat$proportion)
composition <- gam(
  gamlss_model, family = dirichlet(), data = dat, method = "REML"
)
check_gamlss_gradient(composition, dat, "dirichlet")
check_gamlss_selection(dirichlet, dat, "dirichlet")
