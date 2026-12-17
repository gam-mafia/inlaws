source("helpers.R", local = TRUE)

links <- c("logit", "probit", "cloglog", "loglog", "cauchit")

# All derivative components against independent central differences.
y <- rep(1:5, 3)
mu <- seq(-2, 2, length.out = length(y))
th <- log(c(0.7, 1.2, 0.9))
w <- seq(0.5, 2, length.out = length(y))
w[3] <- 0
h <- 1e-5
for (link in links) {
  f <- cumulative_link(R = 5, link = link)
  dd <- function(mu = mu, theta = th) f$Dd(y, mu, theta, w, 2)
  a <- dd(mu, th)
  plus <- dd(mu + h, th)
  minus <- dd(mu - h, th)
  for (pair in list(
    c("D", "Dmu"),
    c("Dmu", "Dmu2"),
    c("Dmu2", "Dmu3"),
    c("Dmu3", "Dmu4"),
    c("Dth", "Dmuth"),
    c("Dmuth", "Dmu2th"),
    c("Dmu2th", "Dmu3th"),
    c("Dth2", "Dmuth2"),
    c("Dmuth2", "Dmu2th2")
  )) {
    expect_numeric_equal(
      (plus[[pair[1]]] - minus[[pair[1]]]) / (2 * h),
      a[[pair[2]]],
      tolerance = 2e-5,
      info = paste(
        "link",
        link,
        "pair",
        paste(pair, collapse = ",")
      )
    )
  }
  if (link == "cauchit") {
    expect_numeric_equal(
      (plus$EDmu2 - minus$EDmu2) / (2 * h),
      a$EDmu3,
      tolerance = 2e-5,
      info = paste("link", link)
    )
  }
  expect_numeric_equal(
    a$D,
    f$dev.resids(y, mu, w, th),
    tolerance = 1e-6,
    info = paste("link", link)
  )
  for (j in seq_along(th)) {
    tm <- th
    tp <- tm
    tp[j] <- tp[j] + h
    tm[j] <- tm[j] - h
    dp <- dd(mu, tp)
    dm <- dd(mu, tm)
    expect_numeric_equal(
      (dp$EDmu2 - dm$EDmu2) / (2 * h),
      a$EDmu2th[, j],
      tolerance = 2e-5,
      info = paste(
        "link",
        link,
        "j",
        j
      )
    )
    for (pair in list(
      c("D", "Dth"),
      c("Dmu", "Dmuth"),
      c("Dmu2", "Dmu2th"),
      c("Dmu3", "Dmu3th")
    )) {
      expect_numeric_equal(
        (dp[[pair[1]]] - dm[[pair[1]]]) / (2 * h),
        a[[pair[2]]][, j],
        tolerance = 2e-5,
        info = paste(
          "link",
          link,
          "j",
          j,
          "pair",
          paste(pair, collapse = ",")
        )
      )
    }
    col <- 0L
    for (k in seq_along(th)) {
      for (l in k:length(th)) {
        col <- col + 1L
        if (l == j) {
          for (pair in list(
            c("Dth", "Dth2"),
            c("Dmuth", "Dmuth2"),
            c("Dmu2th", "Dmu2th2")
          )) {
            expect_numeric_equal(
              (dp[[pair[1]]][, k] - dm[[pair[1]]][, k]) / (2 * h),
              a[[pair[2]]][, col],
              tolerance = 2e-5,
              info = paste(
                "link",
                link,
                "j",
                j,
                "k",
                k,
                "l",
                l,
                "pair",
                paste(pair, collapse = ",")
              )
            )
          }
        }
      }
    }
  }
  # Distribution identities, integer quantiles, endpoints, log tails, recycling.
  f$putTheta(th)
  p <- seq(0.01, 0.99, length.out = length(mu))
  q <- f$qf(p, mu)
  expect_true(
    all(q >= 1 & q <= 5),
    info = paste("link", link)
  )
  expect_true(
    all(f$cdf(q, mu) >= p),
    info = paste("link", link)
  )
  expect_true(
    all(f$cdf(q - 1, mu) < p),
    info = paste("link", link)
  )
  expect_true(
    all(f$qf(0, mu) == 1),
    info = paste("link", link)
  )
  expect_true(
    all(f$qf(1, mu) == 5),
    info = paste("link", link)
  )
  expect_numeric_equal(
    f$qf(log(p), mu, log.p = TRUE),
    q,
    tolerance = 1e-6,
    info = paste("link", link)
  )
  expect_numeric_equal(
    f$qf(1 - p, mu, lower.tail = FALSE),
    q,
    tolerance = 1e-6,
    info = paste("link", link)
  )
  expect_numeric_equal(
    f$qf(log1p(-p), mu, lower.tail = FALSE, log.p = TRUE),
    q,
    tolerance = 1e-6,
    info = paste("link", link)
  )
  expect_numeric_equal(
    f$cdf(2.9, mu),
    f$cdf(2, mu),
    tolerance = 1e-6,
    info = paste("link", link)
  )
  expect_numeric_equal(
    f$cdf(q, mu) + f$cdf(q, mu, lower.tail = FALSE),
    rep(1, length(mu)),
    tolerance = 1e-6,
    info = paste("link", link)
  )
  expect_numeric_equal(
    exp(f$cdf(q, mu, log.p = TRUE)),
    f$cdf(q, mu),
    tolerance = 1e-6,
    info = paste("link", link)
  )
  expect_true(
    all(f$cdf(-Inf, mu) == 0),
    info = paste("link", link)
  )
  expect_true(
    all(f$cdf(Inf, mu) == 1),
    info = paste("link", link)
  )
  expect_true(
    is.na(f$cdf(NA_real_, 0)),
    info = paste("link", link)
  )
  expect_true(
    is.na(f$qf(NA_real_, 0)),
    info = paste("link", link)
  )
  expect_true(
    is.na(f$qf(0.5, NA_real_)),
    info = paste("link", link)
  )
  expect_length(
    f$qf(numeric(), 0),
    0,
    info = paste("link", link)
  )
  # Generalized inverse also holds exactly at a cumulative boundary.
  expect_numeric_equal(
    f$qf(f$cdf(2, mu), mu),
    rep(2, length(mu)),
    tolerance = 1e-6,
    info = paste("link", link)
  )
  expect_error(
    f$cdf(1:3, 1:2),
    info = paste("link", link)
  )
  expect_error(
    f$qf(0.5, Inf),
    info = paste("link", link)
  )
  expect_true(
    is.nan(suppressWarnings(f$qf(-0.1, 0))),
    info = paste("link", link)
  )
  set.seed(177)
  sim <- f$rd(rep(0, 25000))
  freq <- tabulate(sim, 5) / length(sim)
  expect_numeric_equal(
    freq,
    diff(f$cdf(0:5, 0)),
    tolerance = 0.02,
    info = paste("link", link)
  )
  expect_identical(
    mgcv::fix.family.rd(f)$rd,
    f$rd,
    info = paste("link", link)
  )
  expect_identical(
    mgcv::fix.family.qf(f)$qf,
    f$qf,
    info = paste("link", link)
  )
}

# Logistic derivatives independently match mgcv's established family.
f <- cumulative_link(R = 5)
a <- f$Dd(y, mu, th, w, 2)
b <- mgcv::ocat(R = 5)$Dd(y, mu, th, w, 2)
for (nm in intersect(names(a), names(b))) {
  expect_numeric_equal(a[[nm]], b[[nm]], tolerance = 2e-7)
}

set.seed(91)
n <- 500L
x <- runif(n, -2, 2)
d <- data.frame(
  x = x,
  y = as.integer(cut(0.6 * x + rlogis(n), c(-Inf, -1, 0.3, 1.4, Inf)))
)
d$ordered <- ordered(d$y)
for (link in links) {
  # Pure ML comparison: no smoothing penalties or REML integration differences.
  if (link != "cauchit") {
    f <- gam(
      y ~ x,
      data = d,
      family = cumulative_link(R = 4, link = link),
      method = "ML"
    )
    p <- MASS::polr(
      ordered ~ x,
      data = d,
      method = if (link == "logit") "logistic" else link,
      control = list(reltol = 1e-10)
    )
    expect_numeric_equal(
      predict(f, type = "response"),
      predict(p, type = "probs"),
      tolerance = 3e-5,
      info = paste("link", link)
    )
    expect_numeric_equal(
      f$family$getTheta(TRUE) - coef(f)[1],
      p$zeta,
      tolerance = 3e-5,
      info = paste("link", link)
    )
  } else {
    # polr clips CDF arguments to +/-100, materially changing Cauchy tails.
    # Compare bam with a direct calculation of the exact Cauchy likelihood.
    f <- bam(
      y ~ x,
      data = d,
      family = cumulative_link(R = 4, link = link),
      method = "ML",
      control = gam.control(epsilon = 1e-12, maxit = 500)
    )
    objective <- function(v) {
      cut <- c(-Inf, -1, -1 + exp(v[3]), -1 + sum(exp(v[3:4])), Inf)
      eta <- v[1] + v[2] * d$x
      -sum(log(pcauchy(cut[d$y + 1L] - eta) - pcauchy(cut[d$y] - eta)))
    }
    ref <- optim(
      c(0, 0.5, 0, 0),
      objective,
      method = "BFGS",
      control = list(reltol = 1e-12)
    )
    expect_numeric_equal(
      c(coef(f), f$family$getTheta()),
      ref$par,
      tolerance = 2e-5,
      info = paste("link", link)
    )
  }
  # Fixed thresholds and serialization retain the same distribution state.
  fixed <- gam(
    y ~ s(x, k = 6),
    data = d,
    method = "REML",
    family = cumulative_link(theta = c(1.3, 1.1), link = link)
  )
  expect_numeric_equal(
    fixed$family$getTheta(TRUE),
    c(-1, 0.3, 1.4),
    tolerance = 1e-6,
    info = paste("link", link)
  )
  z <- unserialize(serialize(fixed, NULL))
  expect_numeric_equal(
    predict(z, type = "response"),
    predict(fixed, type = "response"),
    tolerance = 1e-6,
    info = paste("link", link)
  )
  expect_true(
    all(is.finite(residuals(fixed))),
    info = paste("link", link)
  )
  expect_true(
    all(is.finite(residuals(fixed, type = "response"))),
    info = paste("link", link)
  )
}

# Additional bam fREML route without discretization.
g <- bam(
  y ~ s(x, k = 6),
  data = d,
  family = cumulative_link(R = 4, link = "probit"),
  method = "fREML"
)
expect_true(all(is.finite(coef(g))))

# Distribution callbacks accept fitted and predicted latent locations.
mu <- fitted(g)
expect_length(g$family$rd(mu), n)
expect_numeric_equal(
  g$family$qf(0.5, mu),
  g$family$qf(0.5, predict(g, d, type = "link")),
  tolerance = 1e-6
)
expect_length(g$family$rd(predict(g, d[1:7, ], type = "link")), 7L)

# Reusing a constructor or a previously fitted family preserves each fit's
# thresholds and distribution callbacks, including through bam's final AIC.
for (route in c("gam", "bam", "discrete")) {
  template <- cumulative_link(R = 4, link = "probit")
  initial <- template$getTheta()
  fit <- function(data, family) {
    if (route == "gam") {
      gam(y ~ s(x, k = 6), data = data, family = family, method = "REML")
    } else {
      bam(
        y ~ s(x, k = 6),
        data = data,
        family = family,
        method = "fREML",
        discrete = route == "discrete",
        scale = 1
      )
    }
  }
  first <- fit(d, template)
  old <- first$family$getTheta()
  old_cdf <- first$family$cdf(2, 0)
  altered <- transform(d, y = replace(y, y == 2 & x > 0, 3L))
  second <- fit(altered, first$family)
  expect_true(
    max(abs(second$family$getTheta() - old)) > 0.01,
    info = paste("route", route)
  )
  expect_numeric_equal(
    template$getTheta(),
    initial,
    tolerance = 1e-6,
    info = paste("route", route)
  )
  expect_numeric_equal(
    first$family$getTheta(),
    old,
    tolerance = 1e-6,
    info = paste("route", route)
  )
  expect_numeric_equal(
    first$family$cdf(2, 0),
    old_cdf,
    tolerance = 1e-6,
    info = paste("route", route)
  )
  expect_numeric_equal(
    as.numeric(logLik(second)),
    -sum(second$family$dev.resids(
      second$y,
      fitted(second),
      second$prior.weights
    )) /
      2,
    tolerance = 1e-6,
    info = paste("route", route)
  )
}

# Binary outcome uses the fixed first threshold and still needs higher derivatives.
d$binary <- as.integer(d$y > 2) + 1L
for (link in c("logit", "probit", "cloglog", "cauchit")) {
  engine <- if (link == "cauchit") bam else gam
  f <- engine(
    binary ~ x,
    data = d,
    family = cumulative_link(R = 2, link = link),
    method = "ML",
    control = gam.control(epsilon = 1e-10, maxit = 200)
  )
  b <- glm(I(binary == 1) ~ x, data = d, family = binomial(link))
  expect_numeric_equal(
    predict(f, type = "response")[, 1],
    fitted(b),
    tolerance = 2e-5,
    info = paste("link", link)
  )
}

# Fractional weights and zero-weight observations: compare with frequency expansion.
d$w <- rep(c(0, 1, 2, 3), length.out = n)
f <- gam(
  y ~ x,
  data = d,
  weights = w,
  family = cumulative_link(R = 4, link = "probit"),
  method = "ML"
)
e <- d[rep(seq_len(n), d$w), ]
b <- gam(
  y ~ x,
  data = e,
  family = cumulative_link(R = 4, link = "probit"),
  method = "ML"
)
expect_numeric_equal(
  predict(f, type = "response"),
  predict(b, newdata = d, type = "response"),
  tolerance = 2e-6
)
for (bad in list(NULL, 1, 2.5, NA_real_, Inf, c(3, 4))) {
  expect_error(cumulative_link(R = bad))
}
expect_error(cumulative_link(theta = c(1, 0)))
expect_error(cumulative_link(R = 5, theta = c(1, 2)))
expect_error(cumulative_link(R = 4, link = "identity"))
start_family <- cumulative_link(theta = c(-0.4, 2), link = "probit")
expect_numeric_equal(
  start_family$preinitialize(d$y, start_family)$Theta,
  log(c(0.4, 2)),
  tolerance = 1e-6
)
expect_true(start_family$n.theta == 2L)
expect_error(gam(
  y ~ x,
  data = transform(d, y = y + 0.1),
  family = cumulative_link(R = 4)
))
expect_error(gam(
  y ~ x,
  data = transform(d, y = ordered(y)),
  family = cumulative_link(R = 4)
))
bad_scale <- tryCatch(
  gam(
    y ~ s(x, k = 6),
    data = d,
    family = cumulative_link(R = 4),
    method = "REML",
    scale = 2
  ),
  error = identity
)
expect_inherits(bad_scale, "error")
expect_true(grepl("likelihood scale is fixed", conditionMessage(bad_scale)))

# Extreme-value tails: exact endpoint derivatives avoid catastrophic cancellation.
for (link in c("cloglog", "loglog")) {
  f <- cumulative_link(R = 4, link = link)
  m <- if (link == "cloglog") -100 else 100
  y <- if (link == "cloglog") 4L else 1L
  a <- f$Dd(y, m, c(0, 0), 1, 2)
  z <- if (link == "cloglog") 1 - m else 1 + m
  for (k in 1:4) {
    name <- if (k == 1) "Dmu" else paste0("Dmu", k)
    sign <- if (link == "cloglog") (-1)^k else 1
    expect_numeric_equal(
      a[[name]] / (2 * exp(z)),
      sign,
      tolerance = 1e-12,
      info = paste(
        "link",
        link,
        "k",
        k
      )
    )
  }
  # The opposite end category is nearly certain at these locations. Its
  # vanishing density must not be multiplied by an overflowing polynomial.
  y <- if (link == "cloglog") 1L else 4L
  m <- if (link == "cloglog") -400 else 400
  a <- unlist(f$Dd(y, m, c(0, 0), 1, 2))
  expect_numeric_equal(
    a,
    rep(0, length(a)),
    tolerance = 1e-12,
    info = paste("link", link)
  )
}

# Simulate three categories with a single free threshold.
set.seed(70)
d3 <- data.frame(x = runif(240))
d3$y <- as.integer(cut(sin(5 * d3$x) + rnorm(240), c(-Inf, -1, 1, Inf)))

# Offset handling and response standard errors against manual delta method.
d3$o <- seq(-0.2, 0.2, length.out = nrow(d3))
f <- gam(
  y ~ x + offset(o),
  data = d3,
  family = cumulative_link(R = 3, link = "probit"),
  method = "ML"
)
p <- MASS::polr(
  ordered(y) ~ x + offset(o),
  data = d3,
  method = "probit",
  control = list(reltol = 1e-10)
)
expect_numeric_equal(
  predict(f, type = "response"),
  predict(p, type = "probs"),
  tolerance = 3e-5
)
pr <- predict(f, type = "response", se.fit = TRUE)
lp <- predict(f, se.fit = TRUE)
a <- f$family$getTheta(TRUE)
expect_numeric_equal(
  pr$se.fit[, 1],
  dnorm(a[1] - lp$fit) * lp$se.fit,
  tolerance = 1e-6
)
expect_numeric_equal(
  f$family$cdf(2, 0, logp = TRUE),
  f$family$cdf(2, 0, log.p = TRUE),
  tolerance = 1e-6
)
