# The fitted models supply the design and reference component. Give gratia
# two batches of fixed coefficients, changing only the dispersion between
# batches. The response predictions are identical across batches.
set.seed(716)
n <- 120L
y <- matrix(rgamma(n * 3, shape = c(1, 2, 7)), n, byrow = TRUE)
y <- y / rowSums(y)
dir_fit <- gam(list(y ~ 1, ~ 1, ~ 1), family = dirichlet(2), method = "REML")
a <- plogis(rnorm(n, 2, 0.5))
parts <- cbind(a, other = 1 - a)
ln_fit <- gam(list(parts ~ 1, ~ 1), family = logistic_normal(refcat = "other"),
              method = "REML")

# Public predictions still return mean proportions and compositional centres.
mu <- exp(c(0, coef(dir_fit)[1:2]))
expect_equal(as.numeric(predict(dir_fit, type = "response")[1, ]),
             unname(mu / sum(mu)))
center <- plogis(coef(ln_fit)[1])
expect_equal(as.numeric(predict(ln_fit, type = "response")[1, ]),
             unname(c(center, 1 - center)))

check_draws <- function(fit, beta, means, variances) {
  n <- nrow(fit$y)
  batch <- rep(seq_len(nrow(beta)), each = 100L)
  draws <- beta[batch, , drop = FALSE]
  colnames(draws) <- names(coef(fit))
  z <- gratia::posterior_samples(fit, method = "user", draws = draws,
                                 n_draws = nrow(draws), seed = 41)
  # Put each draw and observation on a row, with one column per component.
  z <- z[order(z$.draw, z$.row, z$.parameter), ]
  simulated <- matrix(z$.response, ncol = ncol(means), byrow = TRUE)
  expect_equal(nrow(simulated), n * length(batch))
  expect_true(all(simulated > 0 & simulated < 1))
  expect_true(max(abs(rowSums(simulated) - 1)) < 1e-14)
  # With 12,000 compositions per batch, allow six Monte Carlo standard
  # errors for the means and 12% relative error for the marginal variances.
  for (i in seq_len(nrow(beta))) {
    x <- simulated[rep(batch == i, each = n), , drop = FALSE]
    info <- paste(fit$family$family, "batch", i)
    se <- sqrt(variances[i, ] / nrow(x))
    expect_true(all(abs(colMeans(x) - means[i, ]) < 6 * se), info = info)
    expect_true(all(abs(apply(x, 2, var) / variances[i, ] - 1) < 0.12),
                info = info)
  }
}

if (requireNamespace("gratia", quietly = TRUE) &&
    utils::packageVersion("gratia") >= "0.12.1") {
  phi <- c(4, 40)
  p <- rbind(c(0.1, 0.2, 0.7), c(0.1, 0.2, 0.7))
  check_draws(dir_fit, cbind(log(2), log(7), log(phi)), p,
              p * (1 - p) / (1 + phi))

  # With the second component as reference, the first is plogis(Z).
  # Integrate over the latent normal to obtain arithmetic moments.
  sigma <- c(0.25, 1.5)
  moment <- function(s, power) {
    integrate(function(z) plogis(2 + s * z)^power * dnorm(z),
              -Inf, Inf, rel.tol = 1e-10)$value
  }
  m <- vapply(sigma, moment, numeric(1), power = 1)
  v <- vapply(sigma, moment, numeric(1), power = 2) - m^2
  check_draws(ln_fit, cbind(2, log(sigma)), cbind(m, 1 - m), cbind(v, v))
}
