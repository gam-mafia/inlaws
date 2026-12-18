source(
  system.file("tinytest", "helpers-beta-nb.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

# Exercise all eight intercept combinations using saved gam() setups.
# Keep the offsets aligned through row omission and remove zero-weight
# observations explicitly from the independent likelihood.
dat$w[seq(1L, nrow(dat), by = 11L)] <- 0
dat$x[7L] <- NA
active <- dat[complete.cases(dat) & dat$w > 0, ]
offsets <- as.matrix(active[, c("ob", "os", "oa")])
saturated <- dpois(active$y, active$y, log = TRUE)
forms <- list(y ~ x + offset(ob), ~ oa + offset(os), ~ ob + offset(oa))
flags <- expand.grid(
  mu = c(TRUE, FALSE), size = c(TRUE, FALSE), shape = c(TRUE, FALSE)
)

for (i in seq_len(nrow(flags))) {
  free <- as.logical(flags[i, ])
  label <- if (any(free)) paste(names(flags)[free], collapse = ", ") else "no intercepts"
  setup <- gam(
    forms, data = dat, family = beta_nb(), weights = w, na.action = na.exclude,
    drop.intercept = !free, fit = FALSE
  )
  fit <- gam(G = setup, method = "REML")

  # Fit just the retained constants with a different optimiser and the
  # Stan parameterisation. No coefficients from the fitted GAM are used.
  objective <- function(par) {
    b <- numeric(3L)
    b[free] <- par
    p <- to_stan(exp(sweep(offsets, 2L, b, "+")))
    ll <- stan_log_mass(active$y, p[, 1L], p[, 2L], p[, 3L])
    2 * sum(active$w * (saturated - ll))
  }
  if (any(free)) {
    ref <- nlminb(
      c(1.5, -0.4, -0.7)[free], objective, control = list(rel.tol = 1e-10)
    )
    expect_equal(ref$convergence, 0L, info = label)
    expected <- ref$objective
  } else {
    expected <- objective(numeric())
  }
  expect_close(fit$null.deviance, expected, info = label)
}
