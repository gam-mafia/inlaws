source(
  system.file(
    "tinytest",
    "helpers-adjacent-category.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

# Check smoothing selection by deleting pairs of observations. Score the
# held-out predictors directly for NCV and along a quadratic path for QNCV.
for (method in c("NCV", "QNCV")) {
  fit <- check_fit(method)
  base <- fitted(fit)[held_rows, , drop = FALSE]
  held <- attr(fit$gcv.ubre, "eta.cv")
  expect_identical(dim(held), dim(base), info = method)
  score <- function(t) {
    -sum(
      d$w[held_rows] *
        observed_log_prob(d$y[held_rows], base + t * (held - base))
    )
  }
  if (fit$method == "NCV") {
    expected <- gamma * score(1) + (1 - gamma) * score(0)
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
    expected <- score(0) + gamma * (first + second / 2)
  }
  expect_close(as.numeric(fit$gcv.ubre), expected, info = method)
}

# Collapse the categories to a binary response and omit rows with
# missing response or offset before constructing the neighbourhoods.
d$binary <- 1L + as.integer(d$y >= 3L)
d$binary[2L] <- NA_integer_
d$a[7L] <- NA_real_
d$w <- 4 * d$w
# Default leave-one-out NCV uses only retained rows.
loo <- gam(
  binary ~ s(x, k = 7) + offset(a),
  data = d,
  weights = w,
  family = adjacent_category(2L),
  method = "NCV",
  na.action = na.exclude
)
expect_identical(loo$method, "NCV")
expect_length(loo$sp, 1L)
expect_true(loo$sp > 0)
expect_identical(loo$outer.info$conv, "full convergence")
expect_true(NROW(attr(loo$gcv.ubre, "eta.cv")) == n - 2L)
