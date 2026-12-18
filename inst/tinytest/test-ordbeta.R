source("helpers-ordbeta.R", local = TRUE)
expect_difference <- function(a, plus, minus, h, tol = 3e-6) {
  fd <- (plus - minus) / (2 * h)
  # Subtraction of large nearly equal derivatives limits attainable FD
  # accuracy, especially for cutpoint effects on beta-dominated curvature.
  rounding <- 64 * .Machine$double.eps * (abs(plus) + abs(minus)) / h
  expect_true(all(is.finite(a)))
  expect_true(all(is.finite(fd)))
  expect_true(all(abs(a - fd) < tol * (1 + abs(a) + abs(fd)) + rounding))
}

make_family <- getFromNamespace(".ordbeta_family", "inlaws")
components <- getFromNamespace(".ordbeta_components", "inlaws")

# The NCV jackknife replaces fitted.values alone. Here the held-out
# predictors reverse the signs of both deviance residuals.
family <- ordbeta()
eta <- c(2, -2)
held <- list(
  family = family, y = c(0.5, 0.5), prior.weights = c(1, 2),
  fitted.values = plogis(eta), linear.predictors = -eta
)
mu <- response_values(eta, family$getTheta(TRUE))[, "mean"]
expect_close(family$residuals(held, "response"), held$y - mu)
expect_identical(sign(family$residuals(held, "deviance")), c(-1, 1))

prediction_contract <- function(object, nd) {
  X <- predict(object, nd, type = "lpmatrix")
  eta <- drop(X %*% coef(object)) + nd$off
  par <- object$family$getTheta(TRUE)
  expected <- response_values(eta, par)
  actual <- predict(object, nd, type = "response", se.fit = TRUE)
  expect_identical(dim(actual$fit), c(nrow(nd), 5L))
  expect_identical(dim(actual$se.fit), dim(actual$fit))
  expect_close(actual$fit, expected)
  expect_close(predict(object, nd, type = "link"), eta)
  expect_close(
    predict(object, nd, type = "link", se.fit = TRUE)$se.fit,
    sqrt(rowSums((X %*% object$Vp) * X))
  )
  # Independently perturb coefficients, holding nuisance parameters fixed.
  h <- 1e-5
  J <- array(0, c(nrow(nd), 5L, ncol(X)))
  for (j in seq_len(ncol(X))) {
    bm <- coef(object)
    bp <- bm
    bp[j] <- bp[j] + h
    bm[j] <- bm[j] - h
    J[,, j] <- (response_values(drop(X %*% bp) + nd$off, par) -
      response_values(drop(X %*% bm) + nd$off, par)) /
      (2 * h)
  }
  for (k in 1:5) {
    jac <- matrix(J[, k, ], nrow(nd), ncol(X))
    expect_close(
      actual$se.fit[, k],
      sqrt(rowSums((jac %*% object$Vp) * jac)),
      1e-7,
      info = paste("index", k)
    )
  }
  for (size in c(1L, 5L, 1000L)) {
    blocked <- predict(
      object,
      nd,
      type = "response",
      se.fit = TRUE,
      block.size = size
    )
    expect_close(
      blocked$fit,
      actual$fit,
      info = paste("size", size)
    )
    expect_close(
      blocked$se.fit,
      actual$se.fit,
      info = paste("size", size)
    )
    expect_close(
      predict(object, nd, type = "response", block.size = size),
      actual$fit,
      info = paste("size", size)
    )
    for (type in c("response", "conditional", "probabilities")) {
      label <- paste(type, "prediction, block size", size)
      columns <- switch(
        type,
        response = 5L,
        conditional = 1L,
        probabilities = 2:4
      )
      helper <- predict_ordbeta(
        object,
        nd,
        type = type,
        se.fit = TRUE,
        block.size = size
      )
      expect_close(
        helper$fit,
        actual$fit[, columns],
        info = label
      )
      expect_close(
        helper$se.fit,
        actual$se.fit[, columns],
        info = label
      )
      expect_close(
        predict_ordbeta(object, nd, type = type, block.size = size),
        helper$fit,
        info = label
      )
      if (type == "probabilities") {
        expect_identical(
          colnames(helper$fit),
          c("p0", "pI", "p1"),
          info = label
        )
        expect_identical(
          colnames(helper$se.fit),
          colnames(helper$fit),
          info = label
        )
      } else {
        expect_true(
          is.null(dim(helper$fit)),
          info = label
        )
        expect_true(
          is.null(dim(helper$se.fit)),
          info = label
        )
      }
    }
  }
  # Direct callback contract: supplied eta takes precedence, and X, beta, off,
  # and Vb are used without reaching into the fitted object.
  cb <- object$family$predict
  direct <- cb(
    object$family,
    se = TRUE,
    X = X,
    beta = coef(object),
    off = nd$off,
    Vb = object$Vp
  )
  expect_close(direct$fit, actual$fit)
  expect_close(direct$se.fit, actual$se.fit)
  expect_identical(colnames(direct$fit), colnames(expected))
  expect_identical(colnames(direct$se.fit), colnames(expected))
  supplied <- cb(
    object$family,
    se = TRUE,
    eta = eta,
    X = X,
    beta = coef(object) + 1,
    off = 100,
    Vb = 4 * object$Vp
  )
  expect_close(supplied$fit, actual$fit)
  expect_close(supplied$se.fit, 2 * actual$se.fit)
  expect_close(cb(object$family, eta = eta)$fit, actual$fit)
  expect_close(
    cb(object$family, X = X, beta = coef(object))$fit,
    response_values(drop(X %*% coef(object)), par)
  )
  expect_close(
    cb(object$family, X = X, beta = coef(object), off = .3)$fit,
    response_values(drop(X %*% coef(object)) + .3, par)
  )
  for (column in c(if (!is.finite(par[2])) 2L, if (!is.finite(par[3])) 4L)) {
    expect_true(
      all(actual$fit[, column] == 0),
      info = paste("column", column)
    )
    expect_true(
      all(actual$se.fit[, column] == 0),
      info = paste("column", column)
    )
  }
  if (object$family$mode == "beta") {
    expect_true(all(actual$fit[, 3] == 1))
    expect_true(all(actual$se.fit[, 3] == 0))
    expect_close(actual$fit[, 1], actual$fit[, 5])
    expect_close(actual$se.fit[, 1], actual$se.fit[, 5])
  }
}

# Check all entries of the derivative contract, including packed cross terms.
for (mode in c("full", "lower", "upper", "beta")) {
  theta <- switch(
    mode,
    full = c(log(9), -0.8, log(2)),
    lower = c(log(9), -0.8),
    upper = c(log(9), 1.2),
    beta = log(9)
  )
  f <- make_family(mode, theta)
  y <- switch(
    mode,
    full = c(0, 0.02, 0.4, 0.95, 1),
    lower = c(0, 0.02, 0.4, 0.95, 0.99),
    upper = c(0.001, 0.02, 0.4, 0.95, 1),
    beta = c(0.001, 0.02, 0.4, 0.95, 0.99)
  )
  w <- c(0.5, 2, 0, 1, 3)
  for (mu in list(
    c(0.07, 0.2, 0.5, 0.8, 0.92),
    c(0.001, 0.02, 0.5, 0.97, 0.999)
  )) {
    h <- pmin(mu, 1 - mu) * 1e-4
    d <- f$Dd(y, mu, theta, w, 2)
    plus <- f$Dd(y, mu + h, theta, w, 2)
    minus <- f$Dd(y, mu - h, theta, w, 2)
    expect_close(
      d$Dmu,
      (f$dev.resids(y, mu + h, w) - f$dev.resids(y, mu - h, w)) / (2 * h),
      2e-6,
      info = paste("mode", mode)
    )
    for (pair in list(
      c("Dmu2", "Dmu"),
      c("Dmu3", "Dmu2"),
      c("Dmu4", "Dmu3"),
      c("Dmuth", "Dth"),
      c("Dmu2th", "Dmuth"),
      c("Dmu3th", "Dmu2th"),
      c("Dmuth2", "Dth2"),
      c("Dmu2th2", "Dmuth2"),
      c("EDmu3", "EDmu2")
    )) {
      expect_close(
        d[[pair[1]]],
        (plus[[pair[2]]] - minus[[pair[2]]]) / (2 * h),
        3e-6,
        info = paste("mode", mode)
      )
    }
    nt <- length(theta)
    packed <- which(upper.tri(matrix(0, nt, nt), diag = TRUE), arr.ind = TRUE)
    packed <- packed[order(packed[, 1], packed[, 2]), , drop = FALSE]
    # A slightly larger theta step avoids subtraction loss when a large
    # mu derivative has only a small dependence on precision near a bound.
    h <- 1e-4
    for (j in seq_along(theta)) {
      tm <- theta
      tp <- tm
      tp[j] <- tp[j] + h
      tm[j] <- tm[j] - h
      plus <- f$Dd(y, mu, tp, w, 2)
      minus <- f$Dd(y, mu, tm, w, 2)
      expect_close(
        d$Dth[, j],
        (f$dev.resids(y, mu, w, tp) - f$dev.resids(y, mu, w, tm)) / (2 * h),
        2e-6,
        info = paste("mode", mode, "j", j)
      )
      for (pair in list(
        c("Dmuth", "Dmu"),
        c("Dmu2th", "Dmu2"),
        c("Dmu3th", "Dmu3"),
        c("EDmu2th", "EDmu2")
      )) {
        expect_difference(
          d[[pair[1]]][, j],
          plus[[pair[2]]],
          minus[[pair[2]]],
          h
        )
      }
      for (k in which(packed[, 2] == j)) {
        i <- packed[k, 1]
        for (pair in list(
          c("Dth2", "Dth"),
          c("Dmuth2", "Dmuth"),
          c("Dmu2th2", "Dmu2th")
        )) {
          expect_difference(
            d[[pair[1]]][, k],
            plus[[pair[2]]][, i],
            minus[[pair[2]]][, i],
            h
          )
        }
      }
    }
    expect_true(all(d$EDmu2 >= 0), info = paste("mode", mode))
    for (level in 0:1) {
      low <- f$Dd(y, mu, theta, w, level)
      for (field in names(low)) {
        expect_close(
          low[[field]],
          d[[field]],
          info = paste(
            "mode",
            mode,
            "level",
            paste(level, collapse = ",")
          )
        )
      }
    }
    one <- f$Dd(y[1], mu[1], theta, w[1], 2)
    expect_identical(dim(one$Dth), c(1L, nt), info = paste("mode", mode))
    for (field in names(one)) {
      expect_close(
        one[[field]],
        if (is.matrix(d[[field]])) {
          d[[field]][1, , drop = FALSE]
        } else {
          d[[field]][1]
        },
        info = paste("mode", mode)
      )
    }
  }
  # The observed curvature averages to the analytic Fisher information.
  m <- 0.37
  p <- components(qlogis(m), f$getTheta(TRUE))
  phi <- exp(theta[1])
  interior <- integrate(
    function(y) {
      f$Dd(y, rep(m, length(y)), theta, rep(1, length(y)), 0)$Dmu2 *
        dbeta(y, m * phi, (1 - m) * phi)
    },
    0,
    1,
    rel.tol = 1e-6
  )$value
  obs <- interior * p[1, 2]
  if (p[1, 1] > 0) {
    obs <- obs + p[1, 1] * f$Dd(0, m, theta, 1, 0)$Dmu2
  }
  if (p[1, 3] > 0) {
    obs <- obs + p[1, 3] * f$Dd(1, m, theta, 1, 0)$Dmu2
  }
  expect_close(
    obs,
    f$Dd(.4, m, theta, 1, 0)$EDmu2,
    1e-5,
    info = paste("mode", mode)
  )
}

# Distribution methods: atoms, continuous quantiles, moments and log tails.
set.seed(420)
for (mode in c("full", "lower", "upper", "beta")) {
  theta <- switch(
    mode,
    full = c(log(12), -1, log(2)),
    lower = c(log(12), -1),
    upper = c(log(12), 1),
    beta = log(12)
  )
  f <- make_family(mode, theta)
  mu <- 0.4
  p <- components(qlogis(mu), f$getTheta(TRUE))
  expect_close(sum(p), 1, info = paste("mode", mode))
  expect_close(f$cdf(0, mu), p[1, 1], info = paste("mode", mode))
  expect_close(f$cdf(1, mu), 1, info = paste("mode", mode))
  expect_close(f$cdf(-1, mu), 0, info = paste("mode", mode))
  expect_close(f$cdf(2, mu), 1, info = paste("mode", mode))
  expect_close(
    f$cdf(1 - 1e-10, mu),
    1 - p[1, 3],
    1e-6,
    info = paste("mode", mode)
  )
  probs <- p[1, 1] + p[1, 2] * c(0.1, 0.5, 0.9)
  expect_close(f$cdf(f$qf(probs, mu), mu), probs, info = paste("mode", mode))
  expect_close(f$qf(c(0, 1), mu), c(0, 1), info = paste("mode", mode))
  if (p[1, 1] > 0) {
    expect_close(f$qf(p[1, 1] / 2, mu), 0, info = paste("mode", mode))
  }
  if (p[1, 3] > 0) {
    expect_close(f$qf(1 - p[1, 3] / 2, mu), 1, info = paste("mode", mode))
  }
  draws <- f$rd(rep(mu, 40000))
  expect_close(
    mean(draws),
    p[1, 3] + p[1, 2] * mu,
    .008,
    info = paste("mode", mode)
  )
  expect_close(var(draws), f$variance(mu), .008, info = paste("mode", mode))
  expect_close(mean(draws == 0), p[1, 1], .008, info = paste("mode", mode))
  expect_close(mean(draws == 1), p[1, 3], .008, info = paste("mode", mode))
  expect_close(
    exp(f$cdf(.3, mu, logp = TRUE)),
    f$cdf(.3, mu),
    info = paste("mode", mode)
  )
}
f <- make_family("upper", c(log(10), 1))
expect_true(is.finite(f$cdf(1e-100, 0.8, logp = TRUE)))
expect_true(is.na(f$cdf(0.5, NA_real_)))
expect_true(is.na(f$qf(0.5, c(NA_real_, 0.4))[1L]))
expect_true(is.na(f$rd(c(NA_real_, 0.4))[1L]))

# Tight gaps and far-tail cutpoints exercise stable probability arithmetic.
for (cuts in list(c(-20, 20), c(5, 5.0001), c(-30, -29))) {
  theta <- c(log(4), cuts[1], log(diff(cuts)))
  f <- make_family("full", theta)
  m <- c(0.03, 0.5, 0.97)
  y <- c(0, 0.4, 1)
  dd <- f$Dd(y, m, theta, rep(1, 3), 2)
  expect_true(all(vapply(dd, function(x) all(is.finite(x)), logical(1))))
  expect_close(rowSums(components(qlogis(m), f$getTheta(TRUE))), rep(1, 3))
  h <- 1e-4
  for (j in seq_along(theta)) {
    tm <- theta
    tp <- tm
    tp[j] <- tp[j] + h
    tm[j] <- tm[j] - h
    expect_difference(
      dd$Dth[, j],
      f$dev.resids(y, m, 1, tp),
      f$dev.resids(y, m, 1, tm),
      h
    )
  }
}

# Independent simulation with substantial observations in every component.
set.seed(75)
n <- 350
d <- data.frame(x = runif(n, -1, 1), off = runif(n, -0.2, 0.2))
eta <- 0.2 + 1.1 * d$x + d$off
mu <- plogis(eta)
u <- runif(n)
d$y <- rbeta(n, mu * 12, (1 - mu) * 12)
d$y[u < plogis(-1 - eta)] <- 0
d$y[u > 1 - plogis(eta - 1.3)] <- 1
template <- ordbeta()
fit <- gam(y ~ x + offset(off), data = d, family = template, method = "ML")
expect_true(fit$converged)
expect_true(fit$scale == 1)
expect_true(fit$family$n.theta == 3)
expect_true(is.null(attr(fit$family, "G")))
saved <- fit$family$getTheta(TRUE)

# Refit an intercept-only model from the fitted family and check that
# its new cutpoints leave the original prediction function intact.
reuse <- gam(y ~ 1, data = d, family = fit$family, method = "ML")
expect_close(fit$family$getTheta(TRUE), saved)
expect_close(template$getTheta(), c(log(10), -1, log(2)))

# Independent objective, including every likelihood constant, for MLE check.
objective <- function(par, data) {
  eta <- par[1] + par[2] * data$x + data$off
  phi <- exp(par[3])
  lo <- par[4]
  hi <- lo + exp(par[5])
  mu <- plogis(eta)
  y <- data$y
  z <- y == 0
  o <- y == 1
  i <- !z & !o
  ll <- numeric(length(y))
  ll[z] <- plogis(lo - eta[z], log.p = TRUE)
  ll[o] <- plogis(eta[o] - hi, log.p = TRUE)
  ll[i] <- log(plogis(eta[i] - lo) - plogis(eta[i] - hi)) +
    dbeta(y[i], mu[i] * phi, (1 - mu[i]) * phi, log = TRUE)
  -sum(ll)
}
par <- c(coef(fit), fit$family$getTheta())
ref <- optim(
  c(0, 0, log(5), -0.5, log(1)),
  objective,
  data = d,
  method = "BFGS",
  control = list(reltol = 1e-11),
  hessian = TRUE
)
expect_true(ref$convergence == 0)
expect_close(par, ref$par, 2e-4)
expect_close(as.numeric(logLik(fit)), -ref$value, 1e-7)

# Reduced cases, zero weights, absent interiors, and family isolation.
for (mode in c("lower", "upper", "beta")) {
  sub <- d[
    switch(mode, lower = d$y < 1, upper = d$y > 0, beta = d$y > 0 & d$y < 1),
  ]
  g <- suppressMessages(gam(
    y ~ x + offset(off),
    data = sub,
    family = template,
    method = "ML"
  ))
  expect_true(g$converged, info = paste("mode", mode))
  expect_true(g$family$mode == mode, info = paste("mode", mode))
  expect_true(
    g$family$n.theta == if (mode == "beta") 1 else 2,
    info = paste("mode", mode)
  )
  natural <- g$family$getTheta(TRUE)
  expect_true(natural[2] < natural[3], info = paste("mode", mode))
  expect_true(natural[1] > 0, info = paste("mode", mode))
  if (mode %in% c("upper", "beta")) {
    expect_true(natural[2] == -Inf, info = paste("mode", mode))
  }
  if (mode %in% c("lower", "beta")) {
    expect_true(natural[3] == Inf, info = paste("mode", mode))
  }
  expect_close(fit$family$getTheta(TRUE), saved, info = paste("mode", mode))
  prediction_contract(g, d[1:12, c("x", "off")])
  if (mode == "beta") {
    reference <- gam(
      y ~ x + offset(off),
      data = sub,
      family = mgcv::betar(),
      method = "ML"
    )
    expect_close(coef(g), coef(reference), 1e-5, info = paste("mode", mode))
    expect_close(
      g$family$getTheta(TRUE)[1],
      reference$family$getTheta(TRUE),
      1e-5,
      info = paste("mode", mode)
    )
    expect_close(
      as.numeric(logLik(g)),
      as.numeric(logLik(reference)),
      1e-7,
      info = paste("mode", mode)
    )
  }
  d$w <- as.numeric(switch(
    mode,
    lower = d$y < 1,
    upper = d$y > 0,
    beta = d$y > 0 & d$y < 1
  ))
  gw <- suppressMessages(gam(
    y ~ x + offset(off),
    data = d,
    weights = w,
    family = template,
    method = "ML"
  ))
  expect_close(coef(gw), coef(g), 1e-5, info = paste("mode", mode))
  expect_true(
    all(is.finite(gw$family$dev.resids(d$y, gw$fitted.values, d$w))),
    info = paste("mode", mode)
  )
}
expect_error(
  gam(y ~ x, data = d[d$y %in% c(0, 1), ], family = ordbeta(), method = "REML"),
  "precision is unidentified"
)
expect_error(ordbeta(link = "identity"), "logit")
expect_error(ordbeta(start = list(phi = -1)), "positive")
expect_error(ordbeta(start = list(cutpoints = c(1, 0))), "ordered")
expect_error(ordbeta(start = list(other = 1)), "named list")
expect_error(
  gam(
    y ~ x,
    data = d,
    family = ordbeta(start = list(cutpoints = c(-Inf, 1))),
    method = "ML"
  ),
  "active starting"
)
expect_error(
  gam(
    y ~ s(x, k = 6),
    data = d,
    family = ordbeta(),
    scale = 2,
    method = "REML"
  ),
  "likelihood scale is fixed"
)
bad <- d
bad$y[1] <- -1
expect_error(
  gam(y ~ x, data = bad, family = ordbeta(), method = "ML"),
  "responses"
)
bad$y[1] <- Inf
expect_error(
  gam(y ~ x, data = bad, family = ordbeta(), method = "ML"),
  "responses"
)

# Alternative starting values should lead to the same maximum likelihood fit.
custom_start <- gam(
  y ~ x + offset(off),
  data = d,
  family = ordbeta(start = list(phi = 8, cutpoints = c(-1, 1))),
  method = "ML"
)
expect_close(coef(custom_start), coef(fit), 1e-5)

# Smooths, prediction transformations/SEs, offsets and missing values.
set.seed(142)
smooth_data <- data.frame(x = runif(400))
truth <- sin(2 * pi * smooth_data$x)
mu <- plogis(truth)
u <- runif(400)
smooth_data$y <- rbeta(400, mu * 15, (1 - mu) * 15)
smooth_data$y[u < plogis(-1 - truth)] <- 0
smooth_data$y[u > 1 - plogis(truth - 1)] <- 1
for (method in c("ML", "REML")) {
  smooth_fit <- gam(
    y ~ s(x, k = 7),
    data = smooth_data,
    family = ordbeta(),
    method = method
  )
  expect_true(smooth_fit$converged, info = paste("method", method))
  expect_true(
    sqrt(mean((predict(smooth_fit) - truth)^2)) < 0.3,
    info = paste("method", method)
  )
}

uc <- predict_ordbeta(smooth_fit, se.fit = TRUE, unconditional = TRUE)
uc_ref <- predict(
  smooth_fit,
  type = "response",
  se.fit = TRUE,
  unconditional = TRUE
)
expect_close(uc$fit, uc_ref$fit[, 5])
expect_close(uc$se.fit, uc_ref$se.fit[, 5])

# The callback must use the covariance supplied by predict.gam(), including Vc.
X <- predict(smooth_fit, type = "lpmatrix")
eta <- drop(X %*% coef(smooth_fit))
h <- 1e-5
slopes <- (response_values(eta + h, smooth_fit$family$getTheta(TRUE)) -
  response_values(eta - h, smooth_fit$family$getTheta(TRUE))) /
  (2 * h)
expect_true(!is.null(smooth_fit$Vc))
expect_close(
  uc_ref$se.fit,
  abs(slopes) * sqrt(rowSums((X %*% smooth_fit$Vc) * X)),
  1e-7
)
excluded <- predict(
  smooth_fit,
  type = "response",
  exclude = 's(x)',
  se.fit = TRUE
)
expect_close(
  excluded$fit,
  response_values(
    rep(coef(smooth_fit)[1], nrow(smooth_data)),
    smooth_fit$family$getTheta(TRUE)
  )
)
expect_close(predict_ordbeta(smooth_fit, exclude = 's(x)'), excluded$fit[, 5])
expect_close(
  predict_ordbeta(smooth_fit, exclude = 's(x)', se.fit = TRUE)$se.fit,
  excluded$se.fit[, 5]
)
nd <- d[1:12, c("x", "off")]
prediction_contract(fit, nd)
prediction_contract(fit, nd[1, , drop = FALSE])
nd_zero <- nd
nd_zero$off <- 0
prediction_contract(fit, nd_zero)
expect_close(
  predict(fit, type = "response"),
  response_values(fit$linear.predictors, fit$family$getTheta(TRUE))
)
lp <- predict(fit, nd, se.fit = TRUE)
lp <- lapply(lp, as.numeric)
p <- predict_ordbeta(fit, nd, type = "probabilities", se.fit = TRUE)
mu <- predict_ordbeta(fit, nd, type = "conditional", se.fit = TRUE)
pr <- predict_ordbeta(fit, nd, se.fit = TRUE)
expect_true(is.null(dim(mu$fit)))
expect_true(is.null(dim(pr$fit)))
expect_identical(dim(p$fit), c(nrow(nd), 3L))
expect_close(rowSums(p$fit), rep(1, nrow(nd)))
expect_close(pr$fit, p$fit[, 3] + p$fit[, 2] * mu$fit)
expect_close(pr$fit, predict(fit, nd, type = "response")[, 5])
expect_close(
  pr$se.fit,
  predict(fit, nd, type = "response", se.fit = TRUE)$se.fit[, 5]
)
expect_close(mu$fit, plogis(lp$fit))
expect_close(mu$se.fit, plogis(lp$fit) * plogis(-lp$fit) * lp$se.fit)
h <- 1e-5
pp <- components(lp$fit + h, fit$family$getTheta(TRUE))
pm <- components(lp$fit - h, fit$family$getTheta(TRUE))
expect_close(p$se.fit, abs((pp - pm) / (2 * h)) * lp$se.fit, 1e-7)
expect_close(
  pr$se.fit,
  abs(
    (pp[, 3] +
      pp[, 2] * plogis(lp$fit + h) -
      pm[, 3] -
      pm[, 2] * plogis(lp$fit - h)) /
      (2 * h)
  ) *
    lp$se.fit,
  1e-7
)
expect_close(
  residuals(fit, type = "response"),
  d$y - predict(fit, type = "response")[, 5]
)
expect_close(sum(residuals(fit, type = "deviance")^2), deviance(fit), 1e-6)
expect_close(fitted(fit), plogis(predict(fit)))
nd$x[2] <- NA
expect_true(is.na(predict_ordbeta(fit, nd)[2]))
for (size in c(1L, 5L, 1000L)) {
  missing_pred <- predict(
    fit,
    nd,
    type = "response",
    se.fit = TRUE,
    block.size = size
  )
  expect_true(
    all(is.na(missing_pred$fit[2, ])),
    info = paste("size", size)
  )
  expect_true(
    all(is.na(missing_pred$se.fit[2, ])),
    info = paste("size", size)
  )
  expect_identical(
    rownames(missing_pred$fit),
    rownames(nd),
    info = paste("size", size)
  )
  keep <- seq_len(nrow(nd)) != 2L
  omitted <- predict(
    fit,
    nd,
    type = "response",
    se.fit = TRUE,
    na.action = na.omit,
    block.size = size
  )
  expect_close(
    omitted$fit,
    missing_pred$fit[keep, ],
    info = paste("size", size)
  )
  expect_close(
    omitted$se.fit,
    missing_pred$se.fit[keep, ],
    info = paste("size", size)
  )
  for (type in c("response", "conditional", "probabilities")) {
    label <- paste(type, "prediction, block size", size)
    cols <- switch(type, response = 5L, conditional = 1L, probabilities = 2:4)
    helper <- predict_ordbeta(
      fit,
      nd,
      type = type,
      se.fit = TRUE,
      block.size = size
    )
    expect_identical(
      unname(is.na(helper$fit)),
      unname(is.na(missing_pred$fit[, cols])),
      info = label
    )
    expect_identical(
      unname(is.na(helper$se.fit)),
      unname(is.na(missing_pred$se.fit[, cols])),
      info = label
    )
    expect_close(
      helper$fit[!is.na(helper$fit)],
      missing_pred$fit[, cols][!is.na(helper$fit)],
      info = label
    )
    expect_close(
      helper$se.fit[!is.na(helper$se.fit)],
      missing_pred$se.fit[, cols][!is.na(helper$se.fit)],
      info = label
    )
    helper_omit <- predict_ordbeta(
      fit,
      nd,
      type = type,
      se.fit = TRUE,
      na.action = na.omit,
      block.size = size
    )
    expect_close(
      helper_omit$fit,
      omitted$fit[, cols],
      info = label
    )
    expect_close(
      helper_omit$se.fit,
      omitted$se.fit[, cols],
      info = label
    )
  }
}

# Compare omitted rows with the NA placeholders returned by na.exclude.
missing <- d
missing$y[1] <- NA
for (action in list(na.exclude, na.omit)) {
  missing_fit <- gam(
    y ~ x + offset(off),
    data = missing,
    family = ordbeta(),
    method = "ML",
    na.action = action
  )
  if (identical(action, na.exclude)) {
    expect_length(predict_ordbeta(missing_fit), nrow(d))
    expect_true(is.na(predict_ordbeta(missing_fit)[1]))
  }
  pred <- predict(missing_fit, type = "response", se.fit = TRUE)
  for (type in c("response", "conditional", "probabilities")) {
    cols <- switch(type, response = 5L, conditional = 1L, probabilities = 2:4)
    helper <- predict_ordbeta(missing_fit, type = type, se.fit = TRUE)
    expect_identical(
      unname(is.na(helper$fit)),
      unname(is.na(pred$fit[, cols])),
      info = paste("type", type)
    )
    expect_identical(
      unname(is.na(helper$se.fit)),
      unname(is.na(pred$se.fit[, cols])),
      info = paste("type", type)
    )
    expect_close(
      helper$fit[!is.na(helper$fit)],
      pred$fit[, cols][!is.na(pred$fit[, cols])],
      info = paste("type", type)
    )
    expect_close(
      helper$se.fit[!is.na(helper$se.fit)],
      pred$se.fit[, cols][!is.na(pred$se.fit[, cols])],
      info = paste("type", type)
    )
  }
}
expect_error(predict_ordbeta(lm(1:5 ~ 1)), "gam fitted")

# Distribution callbacks use the interior beta mean, not the response mean.
for (new in c(FALSE, TRUE)) {
  mu <- if (new) plogis(predict(fit, d[1:15, ], type = "link")) else fitted(fit)
  set.seed(19)
  draws <- replicate(3, fit$family$rd(mu))
  quant <- sapply(c(0.1, 0.5, 0.9), function(p) fit$family$qf(p, mu))
  expect_true(all(is.finite(draws)))
  expect_true(all(draws >= 0 & draws <= 1))
  expect_true(ncol(draws) == 3)
  expect_true(all(is.finite(quant)))
  expect_true(all(quant >= 0 & quant <= 1))
  expect_true(ncol(quant) == 3)
}
