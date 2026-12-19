source("helpers.R", local = TRUE)

# Include exact, left, right and interval observations at every weight.
set.seed(37)
n <- 144L
d <- data.frame(x = runif(n), w = rep(c(0, 0.5, 1, 2), each = n / 4),
                off = runif(n, -0.1, 0.1))
z <- rgamma(n, 3, rate = 3 / exp(d$x + d$off))
type <- rep(1:4, n / 4)
lo <- ifelse(type == 2, 0, ifelse(type == 4, z * 0.9, z))
hi <- ifelse(type == 3, Inf, ifelse(type == 4, z * 1.1, z))
d$y <- cbind(ifelse(type == 2, hi, lo), ifelse(type == 2, -Inf, hi))

for (kind in c("cgamma", "clognormal")) {
  fit <- gam(y ~ x + offset(off), data = d, weights = w, method = "REML",
             family = if (kind == "cgamma") cgamma() else clognormal())
  f <- fit$family
  theta <- f$getTheta(TRUE)
  draws <- rbind(coef(fit), coef(fit) + c(0.1, -0.2))
  reference <- t(apply(draws, 1L, function(b) {
    mu <- exp(b[1L] + b[2L] * d$x + d$off)
    if (kind == "cgamma") {
      cdf <- function(q) pgamma(q, 1 / theta, scale = mu * theta)
      density <- dgamma(z, 1 / theta, scale = mu * theta)
    } else {
      m <- log(mu) - theta^2 / 2
      cdf <- function(q) plnorm(q, m, theta)
      density <- dlnorm(z, m, theta)
    }
    d$w * log(ifelse(type == 1, density, cdf(hi) - cdf(lo)))
  }))
  expect_numeric_equal(sum(reference[1, ]), logLik(fit), 1e-8, info = kind)
  law <- f$gratia_diagnostics(cbind(fitted(fit)), d$w, 1, fit$y, NULL)
  for (input in list(fit$y, d$y))
    expect_numeric_equal(law$log_lik(input), reference[1, ], 1e-8, info = kind)
  if (requireNamespace("gratia", quietly = TRUE) &&
      "log_lik" %in% getNamespaceExports("gratia")) {
    actual <- gratia::log_lik(fit, method = "user", draws = draws)
    expect_numeric_equal(actual, reference, 1e-8, info = kind)
  }
}
