source("helpers-zoibetals.R", local = TRUE)

derivatives <- getFromNamespace(".bi_derivatives", "inlaws")
prediction <- getFromNamespace(".bi_prediction", "inlaws")

# Independent probability/density integration and differentiation for every mode.
for (mode in c("both", "zero", "one")) {
  f <- zoibetals(mode)
  ep <- f$endpoints
  q <- f$nlp
  e <- c(0.3, log(9), -0.7, 0.4)[seq_len(q)]
  prob <- setNames(c(0, 1, 0), c("p0", "pI", "p1"))
  prob[ep] <- exp(e[-(1:2)])
  prob <- prob / sum(prob)
  m <- plogis(e[1])
  ph <- exp(e[2])
  den <- function(x) prob["pI"] * dbeta(x, m * ph, (1 - m) * ph)
  expect_close(
    prob["p0"] + prob["p1"] + integrate(den, 0, 1)$value,
    1,
    info = mode
  )
  mn <- prob["p1"] + integrate(function(x) x * den(x), 0, 1)$value
  vr <- prob["p1"] + integrate(function(x) x * x * den(x), 0, 1)$value - mn^2
  et <- matrix(e, 1)
  d <- f$gratia_diagnostics(et, 1, 1, NULL, NULL)
  expect_close(d$mean, mn, info = mode)
  expect_close(d$variance, vr, info = mode)
  for (y in c(0, 0.17, 0.83, 1)) {
    if ((y == 0 && mode == "one") || (y == 1 && mode == "zero")) {
      next
    }
    z <- derivatives(y, et, 1.7, ep, f$tri$i2)
    expected <- if (y == 0) {
      log(prob["p0"])
    } else if (y == 1) {
      log(prob["p1"])
    } else {
      log(den(y))
    }
    expect_close(z$l, 1.7 * expected, info = mode)
    step <- 1e-5
    for (j in seq_len(q)) {
      plus <- minus <- et
      plus[j] <- plus[j] + step
      minus[j] <- minus[j] - step
      zp <- derivatives(y, plus, 1.7, ep, f$tri$i2)
      zm <- derivatives(y, minus, 1.7, ep, f$tri$i2)
      expect_close(
        z$l1[j],
        (zp$l - zm$l) / (2 * step),
        2e-6,
        info = paste(mode, "predictor", j)
      )
      expect_close(
        z$l2[f$tri$i2[j, ]],
        (zp$l1 - zm$l1) / (2 * step),
        2e-6,
        info = paste(mode, "predictor", j)
      )
      np <- prediction(plus, ep)$fit
      nm <- prediction(minus, ep)$fit
      expect_close(
        prediction(et, ep)$gradient[,, j],
        (np - nm) / (2 * step),
        2e-6,
        info = paste(mode, "predictor", j)
      )
    }
  }
  # Endpoint jumps and upper/lower tails, with NA propagation.
  expect_close(d$cdf(0), prob["p0"], info = mode)
  expect_close(d$cdf_left(0), 0, info = mode)
  expect_close(d$cdf(1), 1, info = mode)
  expect_close(d$cdf_left(1), 1 - prob["p1"], info = mode)
  for (at in c(-Inf, -0.1, 0, 0.3, 1, 1.1, Inf)) {
    expect_close(d$cdf(at) + d$cdf(at, lower_tail = FALSE), 1, info = mode)
    expect_close(
      d$cdf_left(at) + d$cdf_left(at, lower_tail = FALSE),
      1,
      info = mode
    )
  }
  expect_true(is.na(d$cdf(NA_real_)), info = mode)
  expect_true(is.na(d$cdf_left(NA_real_)), info = mode)
  expect_true(is.na(d$qf(NA_real_)), info = mode)
  expect_close(d$qf(c(0)), 0, info = mode)
  expect_close(d$qf(1), 1, info = mode)
  for (u in c(0.05, 0.3, 0.6, 0.95)) {
    at <- d$qf(u)
    expect_true(d$cdf_left(at) <= u + 1e-10, info = mode)
    expect_true(d$cdf(at) >= u - 1e-10, info = mode)
    expect_close(d$qf(log(u), log_p = TRUE), at, info = mode)
    expect_close(
      d$qf(log1p(-u), log_p = TRUE, lower_tail = FALSE),
      at,
      info = mode
    )
  }
  # Degenerate observations do not define a finite model, but their likelihood
  # derivatives at finite parameter values are still well defined.
  z <- derivatives(
    c(if (mode == "one") 0.3 else 0, 0.2, 1),
    rbind(e, e, rep(Inf, q)),
    c(1, 1, 0),
    ep,
    f$tri$i2
  )
  expect_true(is.finite(z$l), info = mode)
  expect_true(all(z$l1[3, ] == 0), info = mode)
  expect_true(all(z$l2[3, ] == 0), info = mode)
  set.seed(271)
  en <- matrix(rep(e, each = 30000), 30000, q)
  draw <- f$rd(en)
  expect_close(mean(draw), mn, .008, info = mode)
  expect_close(var(draw), vr, .003, info = mode)
  expect_close(mean(draw == 0), prob["p0"], .008, info = mode)
  expect_close(mean(draw == 1), prob["p1"], .008, info = mode)
  ds <- f$gratia_diagnostics(en, 1, 1, draw, en)
  pit <- runif(length(draw), ds$cdf_left(draw), ds$cdf(draw))
  expect_close(mean(pit), .5, .008, info = mode)
  expect_close(var(pit), 1 / 12, .003, info = mode)
  expect_true(max(abs(sort(pit) - ppoints(length(pit)))) < 0.015, info = mode)
  copy <- unserialize(serialize(f, NULL))
  expect_close(copy$cdf(.4, et), f$cdf(.4, et), info = mode)
}
# Direct upper-tail evaluation must retain small endpoint masses.
f <- zoibetals()
et <- matrix(c(0, log(8), -40, -40), 1)
d <- f$gratia_diagnostics(et, 1, 1, NULL, NULL)
expect_close(d$cdf_left(1, log_p = TRUE, lower_tail = FALSE), -40, 1e-12)

# The interior beta regression and the endpoint membership model use
# disjoint parameters. Recover them independently under each endpoint law.
fits <- list()
for (mode in c("both", "zero", "one")) {
  f <- zoibetals(mode)
  q <- f$nlp
  ep <- f$endpoints
  dat <- samples[[mode]]
  forms <- c(list(y ~ x, ~z), rep(list(~z), q - 2L))
  b <- gam(forms, family = f, data = dat, method = "REML")
  fits[[mode]] <- b
  expect_true(b$method == "REML", info = mode)
  expect_true(all(is.finite(coef(b))), info = mode)
  # Independent beta maximum likelihood on the interior (no REML nuisance
  # parameter estimation or separate smoothing selections in this comparison).
  mid <- dat$y > 0 & dat$y < 1
  A <- model.matrix(~x, dat[mid, ])
  B <- model.matrix(~z, dat[mid, ])
  beta_ll <- function(a) {
    mu <- plogis(A %*% a[1:2])
    phi <- exp(B %*% a[3:4])
    -sum(dbeta(dat$y[mid], mu * phi, (1 - mu) * phi, log = TRUE))
  }
  opt <- optim(
    coef(b)[1:4] + 0.02,
    beta_ll,
    method = "BFGS",
    control = list(reltol = 1e-12, maxit = 1000)
  )
  expect_close(coef(b)[1:4], opt$par, 3e-5, info = mode)
  expect_close(beta_ll(coef(b)[1:4]), opt$value, 1e-9, info = mode)
  if (q == 3L) {
    dat$member <- dat$y == if (mode == "zero") 0 else 1
    independent <- glm(member ~ z, data = dat, family = binomial())
    expect_close(tail(coef(b), 2), coef(independent), 1e-6, info = mode)
    membership_ll <- as.numeric(logLik(independent))
  } else {
    Z <- model.matrix(~z, dat)
    membership <- function(a) {
      pp <- exp(cbind(Z %*% a[1:2], 0, Z %*% a[3:4]))
      pp <- pp / rowSums(pp)
      cl <- ifelse(dat$y == 0, 1, ifelse(dat$y == 1, 3, 2))
      -sum(log(pp[cbind(seq_len(n), cl)]))
    }
    mem <- optim(
      tail(coef(b), 4) + 0.02,
      membership,
      method = "BFGS",
      control = list(reltol = 1e-12)
    )
    expect_close(tail(coef(b), 4), mem$par, 3e-5, info = mode)
    membership_ll <- -mem$value
  }
  expect_close(
    as.numeric(logLik(b)),
    -opt$value + membership_ll,
    1e-8,
    info = mode
  )
  pr <- predict_zoibetals(b, type = "all", se.fit = TRUE)
  expect_identical(
    colnames(pr$fit),
    c("mu", "phi", "p0", "pI", "p1", "mean", "variance"),
    info = mode
  )
  expect_true(all(is.finite(pr$se.fit)), info = mode)
  expect_true(is.na(b$deviance), info = mode)
  expect_true(is.na(b$null.deviance), info = mode)
  expect_close(rowSums(pr$fit[, 3:5]), rep(1, n), info = mode)
  expect_close(predict_zoibetals(b), pr$fit[, 6], info = mode)
  expect_close(
    predict_zoibetals(b, type = "variance"),
    pr$fit[, 7],
    info = mode
  )
  expect_close(
    residuals(b, type = "response"),
    dat$y - pr$fit[, 6],
    info = mode
  )
  expect_close(
    residuals(b, type = "pearson"),
    (dat$y - pr$fit[, 6]) / sqrt(pr$fit[, 7]),
    info = mode
  )
  if (mode != "both") {
    disabled <- if (mode == "zero") "p1" else "p0"
    expect_true(all(pr$fit[, disabled] == 0), info = mode)
    expect_true(all(pr$se.fit[, disabled] == 0), info = mode)
  }
  nd <- dat[1:4, ]
  expect_close(
    predict_zoibetals(b, nd, type = "all", block.size = 1),
    pr$fit[1:4, ],
    info = mode
  )
  # Full covariance delta method, checked independently by coefficient differences.
  J <- matrix(0, 4, length(coef(b)))
  h <- 1e-5
  for (j in seq_along(coef(b))) {
    bp <- bm <- b
    bp$coefficients[j] <- coef(b)[j] + h
    bm$coefficients[j] <- coef(b)[j] - h
    J[, j] <- (predict_zoibetals(bp, nd) - predict_zoibetals(bm, nd)) / (2 * h)
  }
  expect_close(
    pr$se.fit[1:4, 6],
    sqrt(rowSums((J %*% vcov(b)) * J)),
    2e-6,
    info = mode
  )

  # Compare integer weights with replication, then check fractional weights.
  dat$w <- rep(c(0, 1, 2, 3), length.out = n)
  w <- gam(forms, family = f, data = dat, weights = w, method = "REML")
  r <- gam(
    forms,
    family = f,
    data = dat[rep(seq_len(n), dat$w), ],
    method = "REML"
  )
  expect_close(coef(w), coef(r), 2e-6, info = mode)
  expect_close(logLik(w), logLik(r), 2e-7, info = mode)
  frac <- gam(
    forms,
    family = f,
    data = dat,
    weights = dat$w / 2,
    method = "REML"
  )
  expect_close(coef(w), coef(frac), 2e-6, info = mode)
  # Offsets in every predictor: algebraically equivalent to coefficient shifts.
  dat$o1 <- 0.2 * dat$x
  dat$o2 <- -0.3 * dat$z
  dat$o3 <- 0.4 * dat$z
  dat$o4 <- -0.2 * dat$z
  of <- c(list(y ~ x + offset(o1), ~ z + offset(o2)), list(~ z + offset(o3)))
  if (q == 4L) {
    of <- c(of, list(~ z + offset(o4)))
  }
  bo <- gam(of, family = f, data = dat, method = "REML")
  expect_close(predict_zoibetals(bo, type = "all"), pr$fit, 2e-5, info = mode)
  dm <- dat
  dm$y[2] <- NA
  dm$z[3] <- NA
  missing <- gam(
    forms,
    family = f,
    data = dm,
    na.action = na.exclude,
    method = "REML"
  )
  pm <- predict_zoibetals(missing, type = "all")
  expect_true(nrow(missing$model) == n - 2, info = mode)
  expect_true(nrow(pm) == n, info = mode)
  expect_true(all(is.na(pm[2:3, ])), info = mode)
}

# Share the effect of x between the beta mean and zero probability.
# Check that robust covariance and response uncertainty remain finite.
b <- fits$both
dat <- b$model
shared <- gam(
  list(y ~ 1, ~z, ~z, ~z, 1 + 3 ~ x - 1),
  data = dat,
  family = zoibetals(),
  method = "REML"
)
expect_true(all(is.finite(coef(shared))))
expect_true(all(is.finite(vcov(shared, sandwich = TRUE))))
expect_true(all(is.finite(predict_zoibetals(shared, se.fit = TRUE)$se.fit)))

# Validate each endpoint configuration and reject unsupported methods.
expect_error(residuals(b), "deviance residuals are undefined")
expect_error(zoibetals("invalid"), "arg")
expect_error(predict_zoibetals(lm(1:5 ~ 1)), "gam fitted")
expect_error(b$family$rd(matrix(0, 2, 7)), "link-scale")
expect_error(
  b$family$ll(
    b$y,
    model.matrix(b),
    coef(b),
    b$prior.weights,
    b$family,
    deriv = 2
  ),
  "EFS REML"
)
expect_error(
  b$family$ll(
    b$y,
    model.matrix(b),
    coef(b),
    b$prior.weights,
    b$family,
    ncv = TRUE
  ),
  "EFS REML"
)
for (mode in c("both", "zero", "one")) {
  f <- zoibetals(mode)
  v <- f$validate
  yy <- c(0, 0.2, 0.4, 0.7, 1)
  if (mode == "zero") {
    yy <- yy[-5]
  }
  if (mode == "one") {
    yy <- yy[-1]
  }
  v(yy, rep(1, length(yy)))
  expect_error(
    v(c(yy, Inf), rep(1, length(yy) + 1)),
    "finite numeric",
    info = mode
  )
  expect_error(
    v(c(yy, -0.1), rep(1, length(yy) + 1)),
    "responses in",
    info = mode
  )
  expect_error(v(yy, rep(0, length(yy))), "positive total", info = mode)
  expect_error(v(yy, rep(-1, length(yy))), "nonnegative", info = mode)
  expect_error(
    v(c(0, 0.2, 0.2, 1), rep(1, 4)),
    if (mode == "both") "distinct" else "excluded",
    info = mode
  )
  expect_error(v(c(0.2, 0.4, 0.7), rep(1, 3)), "active endpoint", info = mode)
  for (end in f$endpoints) {
    w <- rep(1, length(yy))
    w[yy == if (end == "p0") 0 else 1] <- 0
    expect_error(v(yy, w), "active endpoint", info = mode)
  }
  if (mode != "both") {
    expect_error(
      v(c(yy, if (mode == "zero") 1 else 0), c(rep(1, length(yy)), 0)),
      "excluded",
      info = mode
    )
  }
}

# Sparse, but present, endpoints are retained in the requested model.
ds <- data.frame(y = c(0, 1, seq(0.1, 0.9, length.out = 98)))
sparse <- gam(
  list(y ~ 1, ~1, ~1, ~1),
  data = ds,
  family = zoibetals(),
  method = "REML"
)
expect_close(
  predict_zoibetals(sparse, type = "probabilities")[1, ],
  c(.01, .98, .01),
  1e-6
)

# QQ simulation uses the link-scale callback and complete Pearson discrepancy.
path <- tempfile(fileext = ".pdf")
pdf(file = path)
tryCatch(
  qq.gam(fits$both, type = "pearson", rep = 5),
  finally = invisible(dev.off())
)
expect_true(file.size(path) > 0)
unlink(path)

# Check quantile residuals when gratia supports the extensible
# response distribution interface.
if (
  requireNamespace("gratia", quietly = TRUE) &&
    exists(
      "response_distribution",
      envir = asNamespace("gratia"),
      inherits = FALSE
    )
) {
  for (mode in names(fits)) {
    b <- fits[[mode]]
    pit <- gratia::quantile_residuals(b, type = "pit", seed = 91)
    qr <- gratia::quantile_residuals(b, type = "quantile", seed = 91)
    expect_length(pit, length(b$y), info = mode)
    expect_true(all(is.finite(qr)), info = mode)
    expect_true(all(pit >= 0 & pit <= 1), info = mode)
    expect_close(qnorm(pit), qr, 1e-10, info = mode)
    dr <- gratia::dharma_residuals(b, n = 20, seed = 92)
    expect_length(dr, length(b$y), info = mode)
    expect_true(all(dr >= 0 & dr <= 1), info = mode)
  }
}

# A single parameter row can evaluate an entire CDF/quantile grid.
for (mode in c("both", "zero", "one")) {
  f <- zoibetals(mode)
  et <- matrix(c(0.4, log(7), -0.8, 0.3)[seq_len(f$nlp)], 1)
  d <- f$gratia_diagnostics(et, 1, 1, NULL, NULL)
  grid <- c(-Inf, 0, 0.2, 0.7, 1, Inf)
  expect_close(d$cdf(grid), vapply(grid, d$cdf, numeric(1)), info = mode)
  expect_close(
    d$cdf_left(grid),
    vapply(grid, d$cdf_left, numeric(1)),
    info = mode
  )
  u <- c(0, 0.1, 0.3, 0.7, 0.99, 1)
  expect_close(d$qf(u), vapply(u, d$qf, numeric(1)), info = mode)
  expect_length(d$cdf(numeric()), 0, info = mode)
  expect_length(d$qf(numeric()), 0, info = mode)
  # Additional derivative regimes: small shapes, strong membership logits,
  # concentrated beta responses, and predictors away from a zero intercept.
  for (ee in list(c(-3, log(0.6), 2, -4), c(2, log(80), -3, 1))) {
    e <- matrix(ee[seq_len(f$nlp)], 1)
    h <- 1e-5
    z <- derivatives(0.31, e, 0.6, f$endpoints, f$tri$i2)
    for (j in seq_len(f$nlp)) {
      plus <- minus <- e
      plus[j] <- plus[j] + h
      minus[j] <- minus[j] - h
      zp <- derivatives(0.31, plus, 0.6, f$endpoints, f$tri$i2)
      zm <- derivatives(0.31, minus, 0.6, f$endpoints, f$tri$i2)
      expect_close(
        z$l1[j],
        (zp$l - zm$l) / (2 * h),
        2e-6,
        info = paste(mode, "predictor", j)
      )
      expect_close(
        z$l2[f$tri$i2[j, ]],
        (zp$l1 - zm$l1) / (2 * h),
        2e-6,
        info = paste(mode, "predictor", j)
      )
    }
  }
}
f <- zoibetals()
et <- matrix(c(0, log(8), -40, -40), 1)
d <- f$gratia_diagnostics(et, 1, 1, NULL, NULL)
# The log CDF left of one retains the tiny atom even when 1-p1 rounds to one.
expect_true(d$cdf_left(1, log_p = TRUE) < 0)
expect_true(abs(d$cdf_left(1, log_p = TRUE) / (-exp(-40)) - 1) < 1e-12)
