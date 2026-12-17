source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-zipoisson.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# With the same prior weights, estimate both penalties first by NCV
# and then by its quadratic approximation.
check_zip_fit("NCV")
check_zip_fit("QNCV")

source(
  system.file(
    "tinytest",
    "helpers-zipoisson-ncv.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# A five-point stencil checks both the gradient and the Hessian of
# REML with respect to the two log smoothing parameters.
step <- 0.01
stencil <- c(1, -8, 8, -1) / (12 * step)
for (j in seq_along(rho)) {
  shifts <- matrix(0, length(rho), 4L)
  shifts[j, ] <- step * c(-2, -1, 1, 2)
  shifted <- lapply(seq_len(ncol(shifts)), function(k) {
    fit_at(rho + shifts[, k])
  })
  expect_scaled_equal(
    base$REML1[j],
    sum(stencil * vapply(shifted, `[[`, numeric(1), "REML")),
    tolerance = 1e-4,
    info = paste("j", j)
  )
  expect_scaled_equal(
    base$REML2[, j],
    vapply(shifted, `[[`, numeric(length(rho)), "REML1") %*% stencil,
    tolerance = 2e-4,
    info = paste("j", j)
  )
}

# Compare both NCV gradients with symmetric differences of the score.
for (quad in c(FALSE, TRUE)) {
  fit <- fit_at(rho, score = "NCV", quad = quad)
  for (j in seq_along(rho)) {
    shift <- rep(0, length(rho))
    shift[j] <- 1e-4
    plus <- fit_at(rho + shift, score = "NCV", quad = quad)$NCV
    minus <- fit_at(rho - shift, score = "NCV", quad = quad)$NCV
    expect_scaled_equal(
      fit$NCV1[j],
      (as.numeric(plus) - as.numeric(minus)) / (2 * shift[j]),
      tolerance = 1e-4,
      info = paste("quad", quad, "j", j)
    )
  }
}
