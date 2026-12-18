source(system.file("tinytest", "helpers.R", package = "inlaws", mustWork = TRUE),
       local = TRUE)

# The NCV jackknife evaluates deviance before the fit has a cache, first
# at the fitted parameters and again at the held-out parameters. Check
# the resulting covariance against a direct likelihood calculation.
set.seed(42)
n <- 120L
i <- seq_len(n)
nei <- list(a = as.vector(rbind(i, c(i[-1], 1L))), ma = 2L * i, d = i, md = i)
d <- data.frame(x = runif(n), z = runif(n))
d$y <- rbeta(n, exp(d$x) * 3, exp(1 - d$x) * 3)
d$k <- rbinom(n, 10, d$y)
d$zi <- ifelse(runif(n) < 0.2, 0, d$k)

reference <- function(object, type = "deviance", ...) {
  y <- object$y
  pars <- object$fitted.values
  m <- object$family$trials
  zi <- if (ncol(pars) == 3L) pars[, 3L] else numeric(length(y))
  expected <- if (is.null(m)) pars[, 1L] else m * pars[, 1L] * (1 - zi)
  dev <- vapply(seq_along(y), function(j) {
    loglik <- function(p) {
      a <- p * pars[j, 2L]
      b <- (1 - p) * pars[j, 2L]
      if (is.null(m)) return(dbeta(y[j], a, b, log = TRUE))
      ll <- lchoose(m[j], y[j]) + lbeta(y[j] + a, m[j] - y[j] + b) - lbeta(a, b)
      if (y[j] == 0) return(log(zi[j] + (1 - zi[j]) * exp(ll)))
      log1p(-zi[j]) + ll
    }
    sat <- if (!is.null(m) && y[j] == 0) 0 else if (!is.null(m) && y[j] == m[j]) {
      log1p(-zi[j])
    } else optimize(loglik, c(0, 1), maximum = TRUE, tol = 1e-10)$objective
    max(0, 2 * (sat - loglik(pars[j, 1L])))
  }, numeric(1))
  ifelse(y < expected, -1, 1) * sqrt(dev)
}

for (family in list(betals(), betabinomial(), zibeta_binomial())) {
  name <- family$family
  form <- switch(name,
    betals = list(y ~ s(x, k = 5), ~ 1),
    betabinomial = list(cbind(k, 10 - k) ~ s(x, k = 5), ~ 1),
    zibeta_binomial = list(cbind(zi, 10 - zi) ~ s(x, k = 5), ~ 1, ~ 1)
  )
  methods <- if (name == "betals") "NCV" else c("NCV", "QNCV")
  ref <- family
  ref$residuals <- reference
  for (method in methods) {
    label <- paste(name, method)
    fit <- function(fam) gam(form, data = d, family = fam, method = method, nei = nei)
    model <- fit(family)
    expect_true(is.matrix(attr(model$Ve, "Vp")), info = label)
    expect_scaled_equal(vcov(model), vcov(fit(ref)), 1e-6, info = label)
  }
}
