source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

# Estimated dispersion: independent mean inversion + direct-sum likelihood.
# Intercept-only mean MLE equals the sample mean. Profile nu independently.
set.seed(320)
for (nu in c(0.5, 3)) {
  yy <- cmp(nu)$rd(rep(3, 160))
  fit <- gam(yy ~ 1, family = cmp(), method = "REML")
  reference <- function(t, restricted = TRUE) {
    jj <- 0:500
    nu0 <- exp(t)
    eval <- function(a) {
      lp <- jj * a - nu0 * lgamma(jj + 1)
      ww <- exp(lp - max(lp))
      list(
        mean = sum(jj * ww) / sum(ww),
        logZ = max(lp) + log(sum(ww)),
        variance = sum(ww * (jj - mean(yy))^2) / sum(ww)
      )
    }
    a <- uniroot(
      function(a) eval(a)$mean - mean(yy),
      c(-20, 20),
      tol = 1e-11
    )$root
    z <- eval(a)
    -sum(yy * a - nu0 * lgamma(yy + 1) - z$logZ) +
      if (restricted) 0.5 * log(length(yy) * mean(yy)^2 / z$variance) else 0
  }
  ref <- optimize(reference, c(log(0.1), log(10)), tol = 1e-8)
  expect_reference_equal(
    fit$family$getTheta(),
    ref$minimum,
    tolerance = 2e-5,
    info = paste("nu", nu)
  )
  expect_reference_equal(
    as.numeric(logLik(fit)),
    -reference(ref$minimum, FALSE),
    tolerance = 2e-6,
    info = paste("nu", nu)
  )
  expect_reference_equal(
    fitted(fit),
    rep(mean(yy), length(yy)),
    tolerance = 1e-7,
    info = paste("nu", nu)
  )
}
