source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

# Construct exact, left-, right- and interval-censored responses.
set.seed(402)
dat <- data.frame(x = runif(250))
dat$y <- rgamma(250, shape = 3, scale = exp(0.5 + sin(2 * pi * dat$x)) / 3)
dat$yc <- cbind(dat$y, dat$y)
il <- dat$y < 0.6
ir <- dat$y > 4
ii <- seq_len(nrow(dat)) %% 4 == 0 & !il & !ir
dat$yc[il, 1] <- 0.6
dat$yc[il, 2] <- -Inf
dat$yc[ir, 1] <- 4
dat$yc[ir, 2] <- Inf
dat$yc[ii, 1] <- floor(dat$y[ii] / 0.2) * 0.2
dat$yc[ii, 2] <- dat$yc[ii, 1] + 0.2

# bam's two fitting paths use the working-curvature fields differently from
# gam. Check both estimated-dispersion paths on the mixed-censoring response.
for (discrete in c(FALSE, TRUE)) {
  b <- mgcv::bam(
    yc ~ s(x, k = 8),
    data = dat,
    family = cgamma(),
    method = "fREML",
    discrete = discrete
  )
  expect_true(all(is.finite(coef(b))), info = paste("discrete", discrete))
  expect_true(all(is.finite(fitted(b))), info = paste("discrete", discrete))
  expect_true(
    is.finite(b$family$getTheta(TRUE)),
    info = paste("discrete", discrete)
  )
  expect_true(b$family$getTheta(TRUE) > 0, info = paste("discrete", discrete))
}

# A new fit from the same constructor object must leave earlier models intact.
for (engine in c("gam", "bam", "discrete")) {
  template <- cgamma()
  fit_family <- function(data) {
    if (engine == "gam") {
      return(gam(
        y ~ s(x, k = 6),
        data = data,
        family = template,
        method = "REML"
      ))
    }
    bam(
      y ~ s(x, k = 6),
      data = data,
      family = template,
      discrete = engine == "discrete"
    )
  }
  first_fit <- fit_family(dat)
  phi <- first_fit$family$getTheta(TRUE)
  first_cdf <- first_fit$family$cdf(1, fitted(first_fit))
  other <- dat
  other$y <- exp(3 * (log(dat$y) - mean(log(dat$y))))
  second_fit <- fit_family(other)
  expect_true(
    abs(second_fit$family$getTheta(TRUE) - phi) > 0.1,
    info = paste("engine", engine)
  )
  expect_reference_equal(
    first_fit$family$getTheta(TRUE),
    phi,
    tolerance = 2e-6,
    info = paste("engine", engine)
  )
  expect_reference_equal(
    first_fit$family$cdf(1, fitted(first_fit)),
    first_cdf,
    tolerance = 2e-6,
    info = paste("engine", engine)
  )
  expect_reference_equal(
    template$getTheta(TRUE),
    1,
    tolerance = 2e-6,
    info = paste("engine", engine)
  )
}
