source(
  system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
  local = TRUE
)

source(
  system.file(
    "tinytest",
    "helpers-hurdle-cumulative.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Score the reverse-ordered deletion pairs independently. Compare NCV
# with the actual change and QNCV with its second-order approximation.
for (method in c("NCV", "QNCV")) {
  fit <- check_fit(method)
  eta_fit <- predict(fit, type = "link")
  expect_identical(fit$family$qapprox, method == "QNCV", info = method)
  eta_all <- eta_fit[held_rows, , drop = FALSE]
  eta_held <- attr(fit$gcv.ubre, "eta.cv")
  expect_identical(dim(eta_held), dim(eta_all), info = method)
  expect_true(all(is.finite(eta_held)), info = method)
  score <- function(t) {
    e <- eta_all + t * (eta_held - eta_all)
    -sum(case_loglik(d$y[held_rows], e, d$w[held_rows]))
  }
  if (method == "NCV") {
    expected <- (1 - gamma) * score(0) + gamma * score(1)
  } else {
    h <- 0.03
    first <- (score(-2 * h) - 8 * score(-h) + 8 * score(h) - score(2 * h)) /
      (12 * h)
    second <- (-score(-2 * h) +
      16 * score(-h) -
      30 * score(0) +
      16 * score(h) -
      score(2 * h)) /
      (12 * h^2)
    expected <- score(0) + gamma * (first + second / 2)
  }
  expect_numeric_equal(fit$gcv.ubre, expected, tolerance = 1e-8, info = method)

  # Use the NCV fit to simulate a reference distribution for Pearson residuals.
  if (
    method == "NCV" &&
      requireNamespace("gratia", quietly = TRUE) &&
      exists(
        "extend_family_distribution",
        envir = asNamespace("gratia"),
        inherits = FALSE
      )
  ) {
    check_plot(gratia::appraise(
      fit,
      type = "pearson",
      method = "simulate",
      n_simulate = 4L,
      seed = 31
    ))
  }
}
