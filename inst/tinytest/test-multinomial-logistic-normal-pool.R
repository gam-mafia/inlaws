source("helpers.R", local = TRUE)
source("helpers-ncv-neighbourhoods.R", local = TRUE)

set.seed(746)
n <- 60L
d <- data.frame(x = runif(n), z = runif(n, -1, 1),
                w = rep(c(0.7, 1.3, 1), n / 3L))
mu <- cbind(sin(2 * pi * d$x), 0, 0.3 - 0.65 * d$z)
err <- sweep(matrix(rnorm(n * 3L), n), 2L, c(0.35, 0.75, 0.55), "*")
rates <- exp(mu + err)
d$y <- t(vapply(seq_len(n), function(i) {
  drop(rmultinom(1L, 30L + i %% 17L, rates[i, ]))
}, integer(3L)))
family <- multinomial_logistic_normal(2, dispersion = "category", refcat = 2L)
form <- list(y ~ s(x, k = 4), ~ z, ~ 1, ~ 1, ~ 1)
G <- gam(form, data = d, family = family, weights = w, fit = FALSE)

# Integrate the two log-ratio errors on an independent Gaussian grid.
# For contrast column a and variance v, the complete Gaussian score for
# log SD is v * ((a' V^-1 e)^2 - a' V^-1 a). Average this under each
# posterior, and evaluate response probabilities under the prior.
check_pool <- function(fit, lambda = 0, by = rep(1L, 3L), label = "",
                       group = 1:3) {
  eta <- predict(fit, type = "link")
  expect_numeric_equal(eta, fit$linear.predictors, tolerance = 1e-8, info = label)
  ix <- 2L + seq_len(max(group))
  log_sd <- eta[1L, ix]
  expect_true(max(abs(sweep(eta[, ix], 2L, log_sd))) < 1e-10, info = label)
  axis <- seq(-8, 8, by = 1 / 8)
  grid <- as.matrix(expand.grid(axis, axis))
  mass <- as.vector(outer(dnorm(axis), dnorm(axis)))
  A <- rbind(c(1, -1, 0), c(0, -1, 1))
  v <- exp(2 * log_sd[group])
  V <- A %*% diag(v) %*% t(A)
  e <- grid %*% chol(V)
  B <- solve(V, A)
  u <- sweep((e %*% B)^2, 2L, colSums(A * B), "-")
  y <- d$y
  N <- rowSums(y)
  posterior <- numeric(nrow(grid))
  prob <- matrix(0, n, 3L)
  for (i in seq_len(n)) {
    a <- e[, 1L] + eta[i, 1L]
    b <- e[, 2L] + eta[i, 2L]
    normalizer <- 1 + exp(a) + exp(b)
    p <- mass * exp(y[i, 1L] * a + y[i, 3L] * b - N[i] * log(normalizer))
    posterior <- posterior + d$w[i] * p / sum(p)
    prob[i, ] <- c(sum(mass * exp(a) / normalizer), sum(mass / normalizer),
                   sum(mass * exp(b) / normalizer)) / sum(mass)
  }
  score <- tapply(v * drop(crossprod(u, posterior)), group, sum)
  penalty <- lambda * (log_sd - ave(log_sd, by))
  expect_true(max(abs(score - penalty)) < 1e-4, info = label)
  rows <- c(3L, 5L, 1L)
  expect_numeric_equal(predict(fit, d[rows, ], type = "response"), prob[rows, ],
                       tolerance = 1e-6, info = label)
  log_sd
}

# A fixed penalty must visibly shrink the differences in log SDs.
# The mean smooth still has its own estimated smoothing parameter.
pool <- multinomial_logistic_normal_pool
plain <- gam(G = G, method = "REML")
raw <- check_pool(plain)
fixed <- gam(G = pool(G, sp = 50), method = "REML")
shrunk <- check_pool(fixed, 50, label = "fixed")
expect_true(sd(shrunk) < 0.6 * sd(raw))

# Two nonadjacent categories share a penalty, so the penalty has rank
# one and the middle (reference) category remains unpenalised.
by <- factor(c("paired", "single", "paired"))
pair <- gam(G = pool(G, by = by, sp = 50), method = "REML")
paired <- check_pool(pair, 50, by, "paired")
expect_true(abs(paired[1L] - paired[3L]) < abs(raw[1L] - raw[3L]))

# The second smoothing parameter controls the log SD contrasts. Leave
# out whole rows in groups of three when selecting it by NCV or QNCV.
setup <- pool(G)
expect_identical(names(setup$sp), c("s(x)", "sd.pool"))
for (label in c("REML", "efs", "NCV", "QNCV")) {
  if (label == "efs") {
    fit <- gam(G = setup, method = "REML", optimizer = "efs")
  } else if (label == "REML") {
    fit <- gam(G = setup, method = "REML", optimizer = c("outer", "bfgs"))
  } else {
    fit <- gam(G = setup, method = label, nei = grouped_neighbours(n))
  }
  ncv <- label %in% c("NCV", "QNCV")
  method <- if (ncv) label else "REML"
  check_neighbourhood_fit(fit, method, label, ncv)
  expect_identical(names(fit$sp), names(setup$sp), info = label)
  check_pool(fit, fit$sp[["sd.pool"]], label = label)
}

# Two SDs shared across three categories give one estimated contrast.
# The shared SD must receive both category scores but only one penalty.
group <- c(2L, 1L, 2L)
grouped <- multinomial_logistic_normal(2, dispersion = group, refcat = 2L)
H <- gam(form[1:4], data = d, family = grouped, weights = w, fit = FALSE)
fit <- gam(G = pool(H), method = "REML")
check_pool(fit, fit$sp[["sd.pool"]], c(1L, 1L), "shared", group)

# At an EFS fixed point, lambda times the posterior second moment of
# this one orthonormal contrast is close to the rank of the penalty.
fit <- gam(G = pool(H), method = "REML", optimizer = "efs")
ix <- unlist(attr(H$X, "lpi")[3:4], use.names = FALSE)
contrast <- c(1, -1) / sqrt(2)
b <- sum(coef(fit)[ix] * contrast)
v <- sum(outer(contrast, contrast) * fit$Vp[ix, ix])
expect_true(abs(fit$sp[["sd.pool"]] * (b^2 + v) - 1) < 0.05)
