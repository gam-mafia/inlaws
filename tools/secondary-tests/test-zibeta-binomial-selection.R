source(
  system.file(
    "tinytest",
    "helpers-zibeta-binomial.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Compare estimated penalties with unit penalties, then verify both NCV
# criteria by evaluating the mass along the path to the held-out predictors.
fits <- lapply(c("NCV", "QNCV"), function(method) {
  fit <- fit_model(method)
  expect_identical(fit$method, method)
  expect_length(fit$sp, 3L)
  expect_true(all(is.finite(fit$sp) & fit$sp > 0))
  expect_true(all(is.finite(fit$Vp)))
  expect_true(is.finite(fit$gcv.ubre))
  expect_identical(fit$outer.info$conv, "full convergence")
  # An independently scored fixed-penalty fit checks that each method took
  # an optimization step with the requested criterion.
  fixed <- fit_model(method, sp = rep(1, 3))
  expect_true(as.numeric(fit$gcv.ubre) < as.numeric(fixed$gcv.ubre) - 0.01)
  fit
})
expect_true(is.null(family$trials))
setup <- gam(form, data = d, family = family, fit = FALSE)

# Reconstruct each held-out score for reordered and repeated trial totals.
for (b in fits) {
  eta <- b$linear.predictors[idx, , drop = FALSE]
  held <- attr(b$gcv.ubre, "eta.cv")
  expect_identical(dim(held), dim(eta))
  expect_true(all(is.finite(held)))
  delta <- held - eta
  score <- function(t) {
    e <- eta + t * delta
    -sum(log(mass(
      d$y[idx],
      d$m[idx],
      plogis(e[, 1L]),
      exp(e[, 2L]),
      plogis(e[, 3L])
    )))
  }
  if (b$method == "NCV") {
    expected <- gamma * score(1) + (1 - gamma) * score(0)
    expect_close(as.numeric(b$gcv.ubre), expected, 1e-8)
  } else {
    h <- 0.01
    first <- (score(-2 * h) - 8 * score(-h) + 8 * score(h) - score(2 * h)) /
      (12 * h)
    second <- (-score(-2 * h) +
      16 * score(-h) -
      30 * score(0) +
      16 * score(h) -
      score(2 * h)) /
      (12 * h^2)
    expect_close(
      as.numeric(b$gcv.ubre),
      score(0) + gamma * (first + second / 2),
      1e-8
    )
  }
}

# Check the optimizer's analytic gradients away from the optimum.
internal <- function(name) getFromNamespace(name, "mgcv")
Sl <- internal("Sl.setup")(setup)
Xr <- internal("Sl.initial.repara")(Sl, setup$X, both.sides = FALSE)
initial <- setup$family$preinitialize(setup)
rho <- c(-0.6, -0.4, 0.8)
criterion <- function(rho, method, deriv = 1L, start = NULL) {
  f <- initial$family
  f$qapprox <- method == "QNCV"
  internal("gam.fit5")(
    Xr,
    initial$y,
    rho,
    Sl,
    weights = initial$w,
    offset = setup$offset,
    family = f,
    scoreType = if (method == "QNCV") "NCV" else method,
    gamma = gamma,
    nei = if (method == "REML") NULL else nei,
    deriv = deriv,
    start = start,
    control = gam.control(epsilon = 1e-10)
  )
}
for (method in c("REML", "NCV", "QNCV")) {
  score <- if (method == "REML") "REML" else "NCV"
  first <- paste0(score, "1")
  base <- criterion(rho, method, deriv = if (method == "REML") 2L else 1L)
  expect_true(all(abs(base[[first]]) > 0.01), info = paste("method", method))
  for (j in seq_along(rho)) {
    h <- 0.004
    step <- numeric(length(rho))
    step[j] <- h
    nearby <- lapply(c(-2, -1, 1, 2), function(k) {
      criterion(rho + k * step, method, start = base$coefficients)
    })
    different <- function(which) {
      v <- lapply(nearby, `[[`, which)
      (v[[1L]] - 8 * v[[2L]] + 8 * v[[3L]] - v[[4L]]) / (12 * h)
    }
    expect_close(
      base[[first]][j],
      different(score),
      1e-4,
      info = paste("method", method, "j", j)
    )
    if (method == "REML") {
      expect_close(
        base$REML2[, j],
        different(first),
        2e-4,
        info = paste("method", method, "j", j)
      )
    }
  }
}
