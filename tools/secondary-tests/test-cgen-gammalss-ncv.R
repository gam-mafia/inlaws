source("helpers-gamma-ncv.R", local = TRUE)

# Vary the mean and scale smoothly and log transformed shape linearly.
# Left, right and interval censoring must survive deletion and subsetting
# while all three predictors retain their offsets.
dat <- gen_gamma_data(210L)
dat$y <- censor_gamma(dat$y)
check_gamma_ncv(dat, cgen_gammalss())
