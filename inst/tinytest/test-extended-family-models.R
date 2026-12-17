source("helpers.R", local = TRUE)
source("helpers-extended-models.R", local = TRUE)

# Treat convergence warnings as failures even if the fit reports success.
options(warn = 2)

# Estimate dispersion and smoothness together by REML ---------------------

# The two censored families must use all four observation types. GP-1
# estimates the variance-to-mean ratio of overdispersed counts. The weekly
# suite estimates CMP dispersion for this weighted model with an offset.
for (name in c("cgamma", "clognormal", "gpoisson")) {
  dat <- extended_data(name)
  spec <- extended_families[[name]]
  fit <- gam(
    y ~ s(x, k = 5) + offset(mean_offset),
    data = dat,
    weights = case_weight,
    family = spec$family(),
    method = "REML"
  )
  check_extended_fit(fit, dat, "REML", NULL, paste(name, "GAM REML"))
}

# Fit all four families with known dispersion using discrete BAM -----------

# fREML selects the smoothness of the mean while holding theta fixed.
# CMP uses nu = 1.5 here so the fit exercises genuine underdispersion.
# scale = 1 keeps the likelihood scale fixed when bam reports logLik().
for (name in names(extended_families)) {
  dat <- extended_data(name)
  spec <- extended_families[[name]]
  fit <- bam(
    y ~ s(x, k = 5) + offset(mean_offset),
    data = dat,
    weights = case_weight,
    family = spec$family(spec$theta),
    method = "fREML",
    discrete = TRUE,
    scale = 1,
    nthreads = 1
  )
  check_extended_fit(
    fit, dat, "fREML", spec$theta, paste(name, "discrete BAM fREML")
  )
}
