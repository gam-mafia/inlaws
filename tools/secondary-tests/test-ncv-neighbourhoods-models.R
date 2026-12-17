directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
source(file.path(directory, "helpers.R"), local = TRUE)
source(file.path(directory, "helpers-ncv-neighbourhoods.R"), local = TRUE)

# Repeat the beta comparisons with REML selecting the smoothing parameter.
# The separate NCV diagnostic depends on the supplied neighbourhoods.
check_beta_omissions(beta_neighbourhood_data(), "REML")

# Three predictors and two scoring rules ----------------------------------

# Use a generalised gamma model to exercise both NCV and QNCV. Its first
# predictor is smooth and the other two are linear. Each has its own offset.
# Omitting x removes a row from both the first and third predictors.
set.seed(23)
n <- 120L
dat <- data.frame(
  x = runif(n),
  z = runif(n),
  a = runif(n, -0.1, 0.1),
  b = runif(n, -0.1, 0.1),
  c = runif(n, -0.05, 0.05)
)
dat$y <- gen_gammalss()$rd(cbind(
  exp(0.5 + 0.5 * sin(6 * dat$x) + dat$a),
  exp(-0.7 + 0.3 * dat$z + dat$b),
  exp(0.2 + 0.1 * dat$x + dat$c)
))
model <- list(y ~ s(x, k = 4) + offset(a), ~ z + offset(b), ~ x + offset(c))
for (method in c("NCV", "QNCV")) {
  fit_gamma <- function(data, neighbours = NULL) {
    gam(
      model, data = data, family = gen_gammalss(),
      method = method, nei = neighbours
    )
  }
  label <- paste("gen_gammalss", method)
  groups <- grouped_neighbours(nrow(dat))
  complete <- fit_gamma(dat, groups)
  check_neighbourhood_fit(complete, method, paste(label, "complete data"))

  # Drop a whole group automatically, then build the same groups on the
  # retained rows. Both the coefficients and NCV scores should agree.
  missing_group <- dat
  missing_group$x[1:3] <- NA
  omitted <- fit_gamma(missing_group, groups)
  check_neighbourhood_fit(omitted, method, paste(label, "omit one group"))
  clean <- missing_group[complete.cases(missing_group), ]
  rebuilt <- fit_gamma(clean, grouped_neighbours(nrow(clean)))
  check_neighbourhood_fit(rebuilt, method, paste(label, "rebuild groups"))
  expect_numeric_equal(omitted$NCV, rebuilt$NCV, tolerance = 1e-7, info = label)
  expect_numeric_equal(
    coef(omitted), coef(rebuilt), tolerance = 1e-7, info = label
  )

  # When three groups lose one row each, rebuild groups of three from
  # complete cases. For one missing row, use default leave-one-out instead.
  partial <- dat
  partial$x[c(2, 5, 8)] <- NA
  clean <- partial[complete.cases(partial), ]
  filtered <- fit_gamma(clean, grouped_neighbours(nrow(clean)))
  check_neighbourhood_fit(filtered, method, paste(label, "partial groups"))

  one_missing <- dat
  one_missing$x[2] <- NA
  implicit <- fit_gamma(one_missing)
  check_neighbourhood_fit(implicit, method, paste(label, "leave-one-out"))
}

# Extended families and discrete BAM --------------------------------------

# Use a count response and a positive continuous response with fixed
# dispersion, then an ordinal probit model with three categories. For the
# ordinal family the simulator accepts the latent predictor directly.
for (name in c("pig", "log_logistic", "cumulative_link")) {
  set.seed(912)
  family <- switch(
    name,
    pig = pig(0.6),
    log_logistic = log_logistic(0.25),
    cumulative_link = cumulative_link(R = 3, link = "probit")
  )
  dat <- data.frame(x = runif(240L))
  eta <- 0.3 + sin(2 * pi * dat$x)
  dat$y <- family$rd(if (name == "cumulative_link") eta else exp(eta))
  model <- y ~ s(x, k = 6)

  # With complete data, grouped deletion should work for both NCV
  # selection and auxiliary NCV diagnostics under REML.
  groups <- grouped_neighbours(nrow(dat), reverse = FALSE)
  for (method in c("NCV", "REML")) {
    fit <- gam(
      model, data = dat, family = family, method = method, nei = groups
    )
    check_neighbourhood_fit(fit, method, paste(name, method, "complete data"))
  }

  # Partial omission requires fresh neighbourhoods. Let gam() construct
  # the default singletons, then supply groups on explicitly filtered rows.
  dat$x[c(2, 5, 8)] <- NA
  implicit <- gam(model, data = dat, family = family, method = "NCV")
  check_neighbourhood_fit(implicit, "NCV", paste(name, "GAM leave-one-out"))
  clean <- dat[complete.cases(dat), ]
  groups <- grouped_neighbours(nrow(clean), reverse = FALSE)
  rebuilt <- gam(
    model, data = clean, family = family, method = "NCV", nei = groups
  )
  check_neighbourhood_fit(rebuilt, "NCV", paste(name, "GAM rebuilt groups"))

  # Repeat both omission routes through discrete BAM, whose working-model
  # NCV score is stored in gcv.ubre.
  implicit_bam <- bam(
    model, data = dat, family = family, method = "NCV", discrete = TRUE
  )
  check_neighbourhood_fit(
    implicit_bam, "NCV", paste(name, "BAM leave-one-out"), ncv = FALSE
  )
  rebuilt_bam <- bam(
    model, data = clean, family = family, method = "NCV",
    discrete = TRUE, nei = groups
  )
  check_neighbourhood_fit(
    rebuilt_bam, "NCV", paste(name, "BAM rebuilt groups"), ncv = FALSE
  )
}
