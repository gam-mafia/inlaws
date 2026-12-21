source("helpers.R", local = TRUE)
source("helpers-ordinal-ratios.R", local = TRUE)

# In the NCV jackknife, mgcv substitutes held-out fitted values but leaves
# linear.predictors at the full fit. Identity links make fitted.values the
# held-out predictors themselves.
wt <- c(1, 0.5, 2, 0)
held <- function(family, y, eta) {
  family$residuals(list(
    family = family, y = y, prior.weights = wt, fitted.values = eta,
    linear.predictors = matrix(0, nrow(eta), ncol(eta))
  ), type = "deviance")
}

eta <- cbind(c(-1.3, 0.4, 0.9, -0.5), 0.3)
counts <- rbind(c(2, 1, 3), c(3, 2, 2), c(1, 3, 1), c(1, 1, 1))
total <- rowSums(counts)
p <- exp(cbind(0, eta))
p <- p / rowSums(p)
dev <- 2 * wt * rowSums(counts * log(counts / (total * p)))
expect_numeric_equal(held(multinomial(2), counts, eta), sqrt(dev), 1e-12)

# At zero latent variation the multinomial logistic-normal log mass
# includes the counting constant, even in the jackknife.
log_mass <- vapply(seq_len(nrow(counts)), function(i) {
  dmultinom(counts[i, ], prob = p[i, ], log = TRUE)
}, numeric(1L))
expect_numeric_equal(
  held(multinomial_logistic_normal(2, sigma = 0), counts, eta),
  sqrt(-2 * wt * log_mass),
  1e-12
)

# Dirichlet-multinomial deviance uses the full log mass.
phi <- c(2, 3, 5, 7)
alpha <- p * phi
log_mass <- lgamma(total + 1) - rowSums(lgamma(counts + 1)) +
  lgamma(phi) - lgamma(total + phi) +
  rowSums(lgamma(alpha + counts) - lgamma(alpha))
expect_numeric_equal(
  held(dirmult(2), counts, cbind(eta, log(phi))),
  sqrt(-2 * wt * log_mass),
  1e-12
)

# An asymmetric stage link distinguishes the two ratio conventions.
y <- c(1L, 2L, 3L, 1L)
families <- list(
  continuation = continuation_ratio(3, "cloglog"),
  stopping = stopping_ratio(3, "cloglog")
)
for (ratio in names(families)) {
  p <- ordinal_prob(eta, "cloglog", ratio)
  mass <- p[cbind(seq_along(y), y)]
  direction <- ifelse(rowSums(p * (col(p) <= y)) < 0.5, -1, 1)
  expect_numeric_equal(
    held(families[[ratio]], y, eta),
    direction * sqrt(-2 * wt * log(mass)),
    1e-12, info = ratio
  )
}
