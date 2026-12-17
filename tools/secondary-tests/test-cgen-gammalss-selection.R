directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-gen-gammalss.R"), local = TRUE)
source("helpers-gamma-selection.R", local = TRUE)

# With a smooth mean and known offsets on both nuisance intercepts, only
# one penalty needs estimating. Compare REML optimisers, then select that
# penalty by leaving out single observations and pairs of censoring bounds.
dat <- cgen_gamma_data()
family <- cgen_gammalss(observe = censoring_process(1, 2))
check_gamma_optimisers(cgen_gamma_formula, dat, family)
check_gamma_selection(cgen_gamma_formula, dat, family, group_size = 2L)
