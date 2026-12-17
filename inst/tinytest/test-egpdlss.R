source("helpers.R", local = TRUE)

f <- egpdlss()
g <- gpdlss()
expect_identical(gpd, gpdlss)
expect_identical(g$family, "gpd")
expect_true(f$nlp == 3L)
expect_error(egpdlss(c("log", "log", "log")), "requires links")
expect_error(egpdlss(c("log", "identity")), "requires links")

# Compare the distribution and log likelihood with the original family
# across negative, near-zero and positive shape values.
mu <- cbind(c(0.5, 1, 2, 3, 4, 5), c(-0.4, -1e-10, 0, 1e-10, 0.2, 1), 1)
eta <- cbind(log(mu[, 1]), log(mu[, 2] + 0.5), 0)
for (p in c(0, 1e-12, 0.01, 0.4, 0.95, 1 - 1e-12, 1)) {
  q <- f$qf(p, mu)
  expect_numeric_equal(
    q,
    g$qf(p, mu[, 1:2]),
    tolerance = 1e-7,
    info = paste("probability", p)
  )
  expect_numeric_equal(
    f$cdf(q, mu),
    g$cdf(q, mu[, 1:2]),
    tolerance = 1e-7,
    info = paste("probability", p)
  )
  expect_numeric_equal(
    f$cdf(q, mu, log_p = TRUE),
    g$cdf(q, mu[, 1:2], logp = TRUE),
    tolerance = 1e-7,
    info = paste("probability", p)
  )
}
y <- f$qf(0.7, mu)
wt <- c(0, 1, 2, 1, 0.3, 3)
dg <- g$ll(y, NULL, NULL, wt, g, eta = eta[, 1:2], deriv = 4, ncv = TRUE)
de <- f$ll(y, NULL, NULL, wt, f, eta = eta, deriv = 4, ncv = TRUE)
expect_numeric_equal(de$l0, dg$l0, tolerance = 1e-7)
for (order in 1:4) {
  # Select the entries with no derivative in the bulk predictor.
  pure <- 1L + c(0L, cumsum(seq_len(order)))
  expect_numeric_equal(
    de[[paste0("l", order)]][, pure],
    dg[[paste0("l", order)]],
    tolerance = 1e-7,
    info = paste("order", order)
  )
}

# An independent log density, and finite differences of packed derivatives
# in the three actual predictors through fourth order for both tail links.
logdensity <- function(y, sigma, xi, kappa) {
  t <- y / sigma
  h <- t
  nz <- xi != 0
  h[nz] <- log1p(xi[nz] * t[nz]) / xi[nz]
  log(kappa) - log(sigma) - (1 + xi) * h + (kappa - 1) * log(-expm1(-h))
}
packed <- function(d) {
  if (!d) {
    return(matrix(integer(), 1, 0))
  }
  p <- as.matrix(expand.grid(rep(list(1:3), d)))
  p <- p[apply(p, 1, function(x) all(diff(x) >= 0)), , drop = FALSE]
  p[do.call(base::order, as.data.frame(p)), , drop = FALSE]
}
fd <- function(f, theta, j, h = 2e-5) {
  step <- numeric(3)
  step[j] <- h
  (f(theta - 2 * step) -
    8 * f(theta - step) +
    8 * f(theta + step) -
    f(theta + 2 * step)) /
    (12 * h)
}
for (link in c("logshift", "identity")) {
  f <- egpdlss(c("log", link, "log"))
  for (shape in c(-0.45, -1e-8, 0, 0.4)) {
    for (kappa in c(0.45, 1, 2.4)) {
      y <- c(0.0001, 0.2, 0.9, 2.4)
      theta <- c(log(1.2), f$linfo[[2]]$linkfun(shape), log(kappa))
      l <- function(theta, d) {
        pars <- matrix(rep(theta, each = length(y)), ncol = 3L)
        code <- c(0L, 1L, 1L, 3L, 4L)[d + 1L]
        f$ll(
          y,
          NULL,
          NULL,
          NULL,
          f,
          eta = pars,
          deriv = code,
          ncv = TRUE
        )[[paste0("l", d)]]
      }
      expect_numeric_equal(
        l(theta, 0L),
        logdensity(y, 1.2, rep(shape, length(y)), kappa),
        tolerance = 1e-7,
        info = paste(
          "link",
          paste(link, collapse = ","),
          "shape",
          paste(shape, collapse = ",")
        )
      )
      for (d in 1:4) {
        actual <- l(theta, d)
        previous <- packed(d - 1L)
        target <- packed(d)
        for (j in 1:3) {
          cols <- apply(cbind(previous, j), 1, function(v) {
            which(apply(target, 1, function(row) all(row == sort(v))))
          })
          expect_numeric_equal(
            fd(function(p) l(p, d - 1L), theta, j),
            actual[, cols],
            tolerance = 8e-05,
            info = paste(
              "link",
              paste(link, collapse = ","),
              "shape",
              paste(shape, collapse = ","),
              "j",
              paste(j, collapse = ",")
            )
          )
        }
      }
    }
  }
}

# Inverting the extended CDF should yield the ordinary GPD
# probability raised to the observation-specific bulk parameter.
f <- egpdlss()
mu <- cbind(c(0.6, 2, 4, 1), c(-0.3, 0, 0.2, 0.4), c(0.6, 1.6, 3, 1.1))
for (p in c(0.001, 0.15, 0.6, 0.95)) {
  q <- f$qf(p, mu)
  expect_numeric_equal(
    f$cdf(q, mu),
    rep(p, nrow(mu)),
    tolerance = 1e-7,
    info = paste("probability", p)
  )
  expect_numeric_equal(
    g$cdf(q, mu[, 1:2])^mu[, 3],
    rep(p, nrow(mu)),
    tolerance = 1e-7,
    info = paste("probability", p)
  )
  expect_numeric_equal(
    f$qf(log1p(-p), mu, log.p = TRUE, lower.tail = FALSE),
    q,
    tolerance = 1e-7,
    info = paste("probability", p)
  )
}
expect_numeric_equal(f$qf(0, mu), rep(0, nrow(mu)), tolerance = 1e-7)
expect_numeric_equal(f$qf(1, mu), c(2, Inf, Inf, Inf), tolerance = 1e-7)
expect_numeric_equal(
  f$cdf(c(-Inf, 0, Inf, Inf), mu),
  c(0, 0, 1, 1),
  tolerance = 1e-7
)
expect_warning(bad_quantile <- f$qf(-1, mu))
expect_true(is.nan(bad_quantile[1]))
expect_warning(bad_cdf <- f$cdf(1, cbind(1, 0, 0)))
expect_true(is.nan(bad_cdf))
expect_true(is.na(f$qf(NA_real_, cbind(1, 0, 1))))
expect_true(is.na(f$cdf(1, cbind(1, 0, NA_real_))))
set.seed(144)
u <- runif(nrow(mu))
set.seed(144)
expect_numeric_equal(f$rd(mu, wt = 2, scale = 3), f$qf(u, mu), tolerance = 1e-7)

# Large kappa preserves a representable log upper tail after the GPD
# survival underflows. Tiny lower quantiles retain the scale factor.
m <- cbind(1, 0, 1e300)
expect_numeric_equal(
  f$cdf(1000, m, log_p = TRUE, lower.tail = FALSE),
  log(1e+300) - 1000,
  tolerance = 1e-7
)
expect_numeric_equal(
  f$qf(log(1e+300) - 1000, m, log.p = TRUE, lower.tail = FALSE),
  1000,
  tolerance = 1e-7
)
m <- cbind(1e100, 0, 1)
expect_numeric_equal(
  log(f$qf(-900, m, log.p = TRUE)),
  log(1e+100) - 900,
  tolerance = 1e-7
)
expect_numeric_equal(
  f$cdf(f$qf(-900, m, log.p = TRUE), m, log_p = TRUE),
  -900,
  tolerance = 1e-7
)
m <- cbind(1, 0, 0.1)
expect_numeric_equal(
  f$cdf(1e-300, m, log_p = TRUE),
  0.1 * log(1e-300),
  tolerance = 1e-7
)
m <- cbind(2, -0.4, 2)
x <- 5 - 1e-7
expect_numeric_equal(
  f$cdf(x, m, log_p = TRUE, lower.tail = FALSE),
  log(2) + 2.5 * log((5 - x) / 5),
  tolerance = 1e-7
)
expect_true(f$cdf(5, m) == 1)
expect_true(f$cdf(5 + 1e-7, m, lower.tail = FALSE) == 0)
et <- matrix(c(log(2), log(0.1), log(2)), nrow = 1)
expect_true(is.finite(f$ll(x, NULL, NULL, 1, f, eta = et)$l))
expect_true(f$ll(5 + 1e-7, NULL, NULL, 1, f, eta = et)$l == -Inf)
expect_true(f$ll(5 + 1e-7, NULL, NULL, 0, f, eta = et)$l == 0)

# Check moments by numerical integration over the exponential variate.
mu <- cbind(2, c(-0.4, -1e-8, 0, 1e-8, 0.2, 0.51, 1.1), 1.7)
di <- f$gratia_diagnostics(mu, 1, 1, NULL, NULL)
expect_true(!di$mean_available)
expect_true(!di$variance_available)
expect_true(is.na(di$mean[7]))
expect_true(all(is.infinite(di$variance[6:7])))
expect_true(di$continuous)
expect_numeric_equal(
  di$qf(
    di$cdf(1, log_p = TRUE, lower_tail = FALSE),
    log_p = TRUE,
    lower_tail = FALSE
  ),
  rep(1, nrow(mu)),
  tolerance = 1e-7
)
for (i in 1:5) {
  xi <- mu[i, 2]
  # G(y) = 1 - exp(-h). The derivative of G(y)^kappa with respect to h.
  y <- function(h) if (xi == 0) 2 * h else 2 * expm1(xi * h) / xi
  reference <- function(k) {
    integrate(
      function(h) {
        y(h)^k * 1.7 * exp(-h) * (-expm1(-h))^0.7
      },
      0,
      100,
      rel.tol = 1e-9
    )$value
  }
  m1 <- reference(1)
  expect_numeric_equal(
    di$mean[i],
    m1,
    tolerance = 1e-7,
    info = paste("index", i)
  )
  expect_numeric_equal(
    di$variance[i],
    reference(2) - m1^2,
    tolerance = 1e-7,
    info = paste("index", i)
  )
}
o <- list(
  y = rep(1, nrow(mu)),
  fitted.values = mu,
  prior.weights = c(rep(1, 6), 0)
)
expect_numeric_equal(f$residuals(o, "response"), 1 - di$mean, tolerance = 1e-7)
expect_warning(rp <- f$residuals(o, "pearson"))
expect_true(is.na(rp[6]))
expect_true(rp[7] == 0)
expect_error(f$residuals(o, "deviance"), "unavailable")
expect_error(
  gam(list(y ~ 1, ~1, ~1), data = data.frame(y = c(0, 1, 2)), family = f),
  "strictly positive"
)

# Small kappa limits of the moments follow from the derivative of log Beta.
k <- 1e-20
d <- f$gratia_diagnostics(cbind(2, 0.2, k), 1, 1, NULL, NULL)
first <- digamma(1) - digamma(0.8)
second <- digamma(1) - digamma(0.6)
expect_numeric_equal(d$mean / k, 2 * first / 0.2, tolerance = 1e-7)
expect_numeric_equal(
  d$variance / k,
  4 * (second - 2 * first) / 0.2^2,
  tolerance = 1e-7
)

# An endpoint smaller than double range must not replace the lower bound.
expect_true(f$cdf(0, cbind(1e-300, -1e+100, 0.8)) == 0)
expect_true(g$cdf(0, cbind(1e-300, -1e+100)) == 0)
