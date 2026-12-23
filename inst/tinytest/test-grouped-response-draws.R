# Group sizes vary independently of the case weights. One omitted
# observation must not shift the training totals for later draws.
set.seed(173)
n <- 180L
dat <- data.frame(x = runif(n, -1, 1), a = runif(n, -0.5, 0.5),
                  b = runif(n, -0.4, 0.4), w = rep(c(0.5, 2, 1), n / 3),
                  m = sample(8:24, n, replace = TRUE))
p <- plogis(dat$x + dat$a)
phi <- 5 * exp(dat$b)
hits <- rbinom(n, dat$m, rbeta(n, p * phi, (1 - p) * phi))
second <- rbinom(n, dat$m - hits, 0.6)
counts <- cbind(one = hits, two = second, three = dat$m - hits - second)
zero <- runif(n) < 0.3
dat$x[4] <- NA_real_
kept <- which(!is.na(dat$x))

for (f in list(beta_binomial(), zibeta_binomial(), dirmult(2), multinomial(2),
               multinomial_logistic_normal(2, refcat = "three"),
               multinomial_logistic_normal(2, sigma = c(0.35, 0, 0.2), refcat = 2))) {
  label <- f$family
  grouped <- label %in% c("betabinomial", "zibeta_binomial")
  y <- if (label == "zibeta_binomial") hits * !zero else hits
  dat$Y <- if (grouped) cbind(y, dat$m - y) else counts
  formulas <- list(Y ~ x + offset(a), ~ offset(b))
  if (f$nlp == 3L) formulas[[3L]] <- ~ 1
  fit <- gam(formulas, family = f, data = dat, weights = w, method = "REML",
             na.action = na.exclude)
  draws <- rbind(coef(fit), coef(fit) + 0.4)

  # Independent predictor calculation checks both offsets and each
  # coefficient draw. The diagnostic factory gets totals in prediction order.
  simulate_draw <- function(beta, data, totals) {
    eta <- cbind(beta[1] + beta[2] * data$x + data$a, beta[3] + data$b)
    if (f$nlp == 3L) eta <- cbind(eta, beta[4])
    mu <- eta
    if (grouped) {
      mu[, 1] <- plogis(eta[, 1])
      mu[, 2] <- exp(eta[, 2])
      if (f$nlp == 3L) mu[, 3] <- plogis(eta[, 3])
    }
    template <- matrix(0, nrow(data), ncol(dat$Y))
    template[, 1] <- totals
    fit$family$gratia_diagnostics(mu, 1, 1, template, eta)$rd()
  }
  set.seed(99)
  training <- grouped_response_draws(fit, draws[, rev(seq_len(ncol(draws)))])
  expected_dim <- if (grouped) c(n - 1L, 2L) else c(n - 1L, 3L, 2L)
  expect_identical(dim(training), expected_dim, info = label)
  if (!grouped)
    expect_identical(dimnames(training)[[2]], colnames(counts), info = label)
  set.seed(99)
  for (j in 1:2) {
    reference <- simulate_draw(draws[j, ], dat[kept, ], dat$m[kept])
    actual <- if (grouped) training[, j] else training[, , j]
    expect_identical(as.numeric(actual), as.numeric(reference), info = label)
  }

  # Reorder and repeat prediction rows. An omitted predictor retains its
  # place in the result and a zero total generates exactly zero counts.
  nd <- dat[c(12, 4, 1, 6, 12), c("x", "a", "b")]
  totals <- c(34, 1, 0, 7, 23)
  expect_error(grouped_response_draws(fit, draws, nd), "total", info = label)
  expect_error(grouped_response_draws(fit, draws, nd, totals[-1]), "total", info = label)
  expect_error(grouped_response_draws(fit, draws, nd, totals + 0.1), "total", info = label)
  set.seed(52)
  new <- grouped_response_draws(fit, unname(draws), nd, totals)
  expect_identical(dim(new), if (grouped) c(5L, 2L) else c(5L, 3L, 2L), info = label)
  set.seed(52)
  for (j in 1:2) {
    actual <- if (grouped) new[, j] else new[, , j]
    expect_true(all(is.na(as.matrix(actual)[2, ])), info = label)
    expect_true(all(as.matrix(actual)[3, ] == 0), info = label)
    reference <- simulate_draw(draws[j, ], nd[-2, ], totals[-2])
    expect_identical(as.numeric(as.matrix(actual)[-2, ]), as.numeric(reference),
                     info = label)
    if (!grouped) expect_identical(unname(rowSums(actual[-2, ])), totals[-2], info = label)
  }
}

# With two categories and fixed dispersion, a single formula suffices.
# Neither a single draw nor a single observation should drop a dimension.
for (f in list(multinomial(1), multinomial_logistic_normal(1, sigma = 0.3))) {
  bin <- gam(cbind(hits, m - hits) ~ x, data = dat, family = f, method = "REML")
  one <- rbind(coef(bin))
  draw <- grouped_response_draws(bin, one, nd[1, , drop = FALSE], 11)
  expect_identical(dim(draw), c(1L, 2L, 1L))
  expect_equal(sum(draw), 11)
  expect_error(grouped_response_draws(bin, one * Inf), "finite matrix")
  colnames(one)[1] <- "other"
  expect_error(grouped_response_draws(bin, one), "names")
}

# A thin-plate basis cannot be evaluated once every prediction row is
# omitted. Keep output dimensions and validate the supplied totals first.
sm <- gam(list(cbind(hits, m - hits) ~ s(x, k = 4), ~ 1), data = dat,
          family = beta_binomial(), method = "REML")
empty <- data.frame(x = c(NA_real_, NA_real_))
draw <- rbind(coef(sm))
expect_identical(grouped_response_draws(sm, draw, empty, c(1, 2)),
                 matrix(NA_real_, 2L, 1L))
expect_error(grouped_response_draws(sm, draw, empty, 1), "per row")
