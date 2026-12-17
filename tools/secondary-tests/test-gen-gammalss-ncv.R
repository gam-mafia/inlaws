source("helpers-gamma-ncv.R", local = TRUE)

# At fixed mean and scale penalties, verify the smoothing derivatives,
# deletion solves and jackknife perturbations for exact observations.
# Log transformed shape varies linearly with x, with its own offset.
dat <- gen_gamma_data()
check_gamma_ncv(dat, gen_gammalss())
