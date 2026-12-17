source("helpers.R", local = TRUE)
source("helpers-clognormal.R", local = TRUE)

# Compare the deviance and AIC contributions with a weighted likelihood
# for exact data, both one-sided tails and two intervals of different width.
family <- clognormal(theta = 0.7)
y <- cbind(
  c(0.5, 1.1, 2, 0.7, 1.4, exp(8), exp(-9)),
  c(0.5, -Inf, Inf, 1.3, 1.40001, Inf, -Inf)
)
mu <- c(1.2, 1.4, 0.8, 1.1, 0.9, 1, 1)
weights <- c(1, 2, 0.5, 3, 1, 0.7, 1)
theta <- log(0.7)
response <- family$prepare.response(y)
eta <- cbind(log(mu), theta)
reference <- sum(lognormal_log_likelihood(y, eta, weights))
saturated <- family$ls(response, weights, theta, 1)
expect_numeric_equal(
  family$aic(response, mu, wt = weights), -2 * reference, tolerance = 1e-6
)
expect_numeric_equal(
  sum(family$dev.resids(response, mu, weights)) / 2 - saturated$ls,
  -reference, tolerance = 1e-6
)

# Differentiate along the arithmetic mean and log SD separately. Each
# field below is a derivative of the named lower-order field on its right.
h <- 2e-5
derivatives <- family$Dd(response, mu, theta, weights, 2)
expect_numeric_equal(
  derivatives$Dmu,
  (family$dev.resids(response, mu + h, weights) -
    family$dev.resids(response, mu - h, weights)) / (2 * h),
  tolerance = 1e-5
)
expect_numeric_equal(
  derivatives$Dth,
  (family$dev.resids(response, mu, weights, theta + h) -
    family$dev.resids(response, mu, weights, theta - h)) / (2 * h),
  tolerance = 1e-5
)

mean_fields <- c(
  Dmu2 = "Dmu", Dmu3 = "Dmu2", Dmu4 = "Dmu3",
  Dmuth = "Dth", Dmu2th = "Dmuth", Dmu3th = "Dmu2th",
  Dmuth2 = "Dth2", Dmu2th2 = "Dmuth2"
)
plus <- family$Dd(response, mu + h, theta, weights, 2)
minus <- family$Dd(response, mu - h, theta, weights, 2)
for (field in names(mean_fields)) {
  previous <- mean_fields[[field]]
  expect_numeric_equal(
    derivatives[[field]], (plus[[previous]] - minus[[previous]]) / (2 * h),
    tolerance = 2e-4, info = paste(field, "via mu")
  )
}

scale_fields <- c(
  Dth2 = "Dth", Dmuth = "Dmu", Dmu2th = "Dmu2",
  Dmu3th = "Dmu3", Dmuth2 = "Dmuth", Dmu2th2 = "Dmu2th"
)
plus <- family$Dd(response, mu, theta + h, weights, 2)
minus <- family$Dd(response, mu, theta - h, weights, 2)
for (field in names(scale_fields)) {
  previous <- scale_fields[[field]]
  expect_numeric_equal(
    derivatives[[field]], (plus[[previous]] - minus[[previous]]) / (2 * h),
    tolerance = 2e-4, info = paste(field, "via log sigma")
  )
}

# The saturated log likelihood also depends on sigma.
plus <- family$ls(response, weights, theta + h, 1)
minus <- family$ls(response, weights, theta - h, 1)
expect_numeric_equal(
  saturated$lsth1, (plus$ls - minus$ls) / (2 * h), tolerance = 1e-6
)
expect_numeric_equal(
  saturated$lsth2, (plus$lsth1 - minus$lsth1) / (2 * h), tolerance = 1e-6
)

# Tiny intervals and extreme tails ---------------------------------------

# The last two endpoints can coincide after taking logarithms. Approximate
# the log mass by log(width) + log density at the lower endpoint.
extreme <- cbind(
  c(exp(10), exp(-10), 1e100),
  c(exp(10.01), exp(-9.99), 1e100 * (1 + 1e-14))
)
ones <- rep(1, 3)
derivatives <- family$Dd(extreme, ones, theta, ones, 2)
expect_true(all(is.finite(unlist(derivatives))))
expect_true(all(is.finite(family$dev.resids(extreme, ones, ones))))
lower <- extreme[3, 1]
upper <- extreme[3, 2]
expect_numeric_equal(
  family$aic(extreme[3, , drop = FALSE], 1, wt = 1),
  -2 * (log(upper - lower) + dlnorm(lower, -0.7^2 / 2, 0.7, log = TRUE)),
  tolerance = 1e-8
)

# Check the mixed fourth derivative far beyond the range where ordinary
# tail probabilities can be differenced without numerical underflow.
tails <- cbind(c(exp(100), exp(-100), exp(100)), c(Inf, -Inf, exp(100.1)))
centre <- family$Dd(tails, ones, theta, ones, 2)
plus <- family$Dd(tails, ones, theta + h, ones, 2)
minus <- family$Dd(tails, ones, theta - h, ones, 2)
expect_numeric_equal(
  centre$Dmu2th2, (plus$Dmu2th - minus$Dmu2th) / (2 * h), tolerance = 1e-6
)
expect_numeric_equal(
  family$aic(tails[1, , drop = FALSE], 1, wt = 1),
  -2 * plnorm(tails[1, 1], -0.7^2 / 2, 0.7, lower.tail = FALSE, log.p = TRUE),
  tolerance = 1e-6
)

# Response validation and row selection ----------------------------------

# Subsetting the prepared response must reorder its censoring attributes.
# Subsetting the original matrix must retain both columns even for one row.
expect_numeric_equal(
  attr(family$subsety(response, c(4, 2)), "censor"), y[c(4, 2), 2],
  tolerance = 1e-6
)
expect_true(is.matrix(family$subsety(y, 1)))

invalid <- list(
  zero = 0, negative = -1, infinite = Inf,
  nonpositive_upper = cbind(1, 0), reversed = cbind(1, 0.5),
  extra_column = matrix(1, 2, 3)
)
for (name in names(invalid)) {
  expect_error(family$prepare.response(invalid[[name]]), info = name)
}
for (theta in list(NA, Inf, c(1, 2))) {
  expect_error(
    clognormal(theta = theta), "theta must be",
    info = paste(theta, collapse = ", ")
  )
}
expect_error(clognormal(link = "identity"), "supports only link")

# Zero requests sigma estimation starting at one on the natural scale.
expect_true(clognormal(0)$n.theta == 1L)
expect_numeric_equal(clognormal(0)$getTheta(TRUE), 1, tolerance = 1e-6)
