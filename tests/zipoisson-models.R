library("inlaws")

near <- function(x, y, tol = 1e-6) {
  stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)),
    max(abs(x - y) / pmax(1, abs(x), abs(y))) < tol)
}

logmass <- function(y, eta) {
  lambda <- exp(eta[, 1L])
  pi <- plogis(eta[, 2L])
  pmf <- (1 - pi) * dpois(y, lambda)
  log(pmf + (y == 0) * pi)
}

set.seed(687)
n <- 480L
d <- data.frame(x = runif(n), z = runif(n), a = runif(n, -.2, .2),
                b = runif(n, -.2, .2), w = rep(c(1, 2, 1, 3), length.out = n))
lambda <- exp(1.2 + .7 * sin(2 * pi * d$x) + d$a)
zero <- plogis(-.55 + 1.4 * cos(2 * pi * d$z) + d$b)
d$y <- rpois(n, lambda) * rbinom(n, 1L, 1 - zero)
d$w[5L] <- 0
form <- list(y ~ s(x, k = 6) + offset(a), ~s(z, k = 6) + offset(b))
sat <- dpois(d$y, d$y, log = TRUE)

for (method in c("REML", "NCV", "QNCV")) {
  fit <- gam(form, family = zipoisson(), data = d, weights = w, method = method)
  stopifnot(identical(fit$method, method), fit$outer.info$conv == "full convergence",
    length(fit$sp) == 2L, all(is.finite(fit$sp)), all(fit$sp > 0),
    is.finite(fit$gcv.ubre), all(is.finite(vcov(fit))))
  if (method == "REML") {
    reml <- fit
  } else {
    stopifnot(identical(fit$family$qapprox, method == "QNCV"), is.finite(fit$NCV))
  }

  eta <- predict(fit, type = "link")
  pars <- fitted(fit)
  stopifnot(identical(colnames(pars), c("lambda", "pi")))
  near(pars, cbind(exp(eta[, 1L]), plogis(eta[, 2L])))
  near(pars, predict(fit, type = "response"))
  expected <- pars[, 1L] * (1 - pars[, 2L])
  variance <- expected * (1 + pars[, 2L] * pars[, 1L])
  ll <- logmass(d$y, eta)
  near(as.numeric(logLik(fit)), sum(d$w * ll))
  near(residuals(fit, "response"), d$y - expected)
  near(residuals(fit, "pearson"), sqrt(d$w / variance) * (d$y - expected))
  near(residuals(fit, "scaled.pearson"), residuals(fit, "pearson"))
  dev <- ifelse(d$y < expected, -1, 1) * sqrt(2 * d$w * (sat - ll))
  near(residuals(fit, "deviance"), dev)
  near(fit$deviance, sum(dev^2))
}

# Hold the offsets fixed while independently maximizing the weighted null model.
null <- optim(c(1, -.5), function(beta) {
  -sum(d$w * logmass(d$y, cbind(beta[1L] + d$a, beta[2L] + d$b)))
}, method = "BFGS", control = list(reltol = 1e-12))
stopifnot(null$convergence == 0L)
near(reml$null.deviance, 2 * (sum(d$w * sat) + null$value))

# Formula offsets must reach both predictors for new data and their uncertainties.
nd <- d[1:9, ]
pr <- predict(reml, nd, type = "response", se.fit = TRUE)
lp <- predict(reml, nd, type = "link", se.fit = TRUE)
near(pr$fit, cbind(exp(lp$fit[, 1L]), plogis(lp$fit[, 2L])))
near(pr$se.fit, lp$se.fit * cbind(pr$fit[, 1L], pr$fit[, 2L] * (1 - pr$fit[, 2L])))
nd$a <- nd$a + .7
nd$b <- nd$b - .4
near(predict(reml, nd, type = "link"), sweep(lp$fit, 2L, c(.7, -.4), "+"))
stopifnot(identical(dim(predict(reml, nd[1L, , drop = FALSE], type = "response")), c(1L, 2L)))

# Integer prior weights are equivalent to replicating observations with a fixed basis.
parametric <- list(y ~ x + offset(a), ~z + offset(b))
weighted <- gam(parametric, data = d, family = zipoisson(), weights = w, method = "REML")
replicated <- gam(parametric, data = d[rep(seq_len(n), d$w), ],
                  family = zipoisson(), method = "REML")
near(coef(weighted), coef(replicated), 1e-5)
near(as.numeric(logLik(weighted)), as.numeric(logLik(replicated)))

# An overflowing fitted mean on a zero-weight row has no weighted residual contribution.
overflow <- d
overflow$a[5L] <- 1000
inactive <- gam(parametric, data = overflow, family = zipoisson(), weights = w,
                method = "REML")
near(coef(inactive), coef(weighted), 1e-5)
stopifnot(is.infinite(fitted(inactive)[5L, 1L]))
for (type in c("deviance", "pearson")) {
  r <- residuals(inactive, type)
  stopifnot(r[5L] == 0)
  near(r, residuals(weighted, type), 1e-5)
}

# Missing values in either predictor and the response preserve alignment.
d$z[2L] <- NA
d$y[3L] <- NA
incomplete <- gam(parametric, data = d, weights = w, family = zipoisson(),
                  method = "REML", na.action = na.exclude)
complete <- gam(parametric, data = d[-c(2, 3), ], weights = w,
                family = zipoisson(), method = "REML")
near(coef(incomplete), coef(complete), 1e-5)
r <- residuals(incomplete, "response")
stopifnot(identical(which(is.na(r)), c(2L, 3L)))
near(r[-c(2, 3)], residuals(complete, "response"))

# Reconstruct both held-out criteria from the independent count likelihood.
d <- d[-c(2, 3), ]
nei <- list(a = c(3L, 4L, 5L, 10L, 11L, 12L), ma = c(3L, 6L),
            d = c(5L, 3L, 11L), md = c(2L, 3L), jackknife = FALSE)
G <- gam(form, family = zipoisson(), data = d, weights = w, fit = FALSE)
Sl <- mgcv:::Sl.setup(G)
X <- mgcv:::Sl.initial.repara(Sl, G$X, both.sides = FALSE)
rho <- rep(log(2), length(G$sp))
gamma <- 1.2
start <- NULL
fit_at <- function(rho, score = "REML", deriv = 1L, quad = FALSE) {
  fam <- G$family
  fam$qapprox <- quad
  mgcv:::gam.fit5(X, G$y, rho, Sl, weights = G$w, offset = G$offset,
    family = fam, scoreType = score, deriv = deriv, gamma = gamma, nei = nei,
    start = start, control = gam.control(epsilon = 1e-10))
}
base <- fit_at(rho, deriv = 2L)
start <- base$coefficients
step <- .01
stencil <- c(1, -8, 8, -1) / (12 * step)
for (j in seq_along(rho)) {
  shifts <- matrix(0, length(rho), 4L)
  shifts[j, ] <- step * c(-2, -1, 1, 2)
  shifted <- lapply(seq_len(ncol(shifts)), function(k) fit_at(rho + shifts[, k]))
  near(base$REML1[j], sum(stencil * vapply(shifted, `[[`, numeric(1), "REML")), 1e-4)
  near(base$REML2[, j], vapply(shifted, `[[`, numeric(length(rho)), "REML1") %*% stencil, 2e-4)
}
for (quad in c(FALSE, TRUE)) {
  fit <- fit_at(rho, score = "NCV", quad = quad)
  eta_cv <- attr(fit$NCV, "eta.cv")
  eta <- fit$linear.predictors[nei$d, , drop = FALSE]
  delta <- eta_cv - eta
  full <- logmass(d$y[nei$d], eta)
  if (quad) {
    # A directional Taylor approximation using independently evaluated masses.
    h <- .01
    minus <- logmass(d$y[nei$d], eta - h * delta)
    plus <- logmass(d$y[nei$d], eta + h * delta)
    change <- (plus - minus) / (2 * h) + (plus + minus - 2 * full) / (2 * h^2)
  } else {
    change <- logmass(d$y[nei$d], eta_cv) - full
  }
  near(as.numeric(fit$NCV), -sum(d$w[nei$d] * (full + gamma * change)), 1e-8)
  for (j in seq_along(rho)) {
    shift <- rep(0, length(rho))
    shift[j] <- 1e-4
    plus <- fit_at(rho + shift, score = "NCV", quad = quad)$NCV
    minus <- fit_at(rho - shift, score = "NCV", quad = quad)$NCV
    near(fit$NCV1[j], (as.numeric(plus) - as.numeric(minus)) / (2 * shift[j]), 1e-4)
  }
}
