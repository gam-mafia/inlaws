# Reassess the guard when mgcv itself can estimate theta with one fixed
# penalty. This fit uses only mgcv, bypassing all inlaws family callbacks.
set.seed(2026)
dat <- data.frame(x = runif(100))
mu <- exp(0.75 + sin(6 * dat$x))
dat$y <- rnbinom(nrow(dat), size = 3, mu = mu)
expect_error(
  mgcv::gam(y ~ s(x, k = 5), family = mgcv::nb(), data = dat,
            method = "REML", optimizer = c("outer", "bfgs"), sp = 0.25),
  gettext("non-conformable arguments", domain = "R"), fixed = TRUE,
  info = "Reassess the fixed smoothing parameter guard if mgcv::nb() fits"
)

# One or more nuisance parameters remain free, even for an ordered beta
# response without endpoints. Vary the number of free cutpoints as well.
n <- nrow(dat)
p <- plogis(sin(6 * dat$x))
b <- rbeta(n, 6 * p, 6 * (1 - p))
positive <- rweibull(n, shape = 2, scale = mu)
censored <- cbind(pmax(0.4, positive), ifelse(positive < 0.4, -Inf, positive))
ordinal <- 1L + (b > 0.3) + (b > 0.6)
cases <- list(
  cgamma = list(cgamma(), censored),
  clognormal = list(clognormal(), censored),
  cmp = list(cmp(), dat$y),
  cumulative_link = list(cumulative_link(3), ordinal),
  cumulative_link4 = list(cumulative_link(4), 1L + floor(4 * b)),
  gpoisson = list(gpoisson(), dat$y),
  log_logistic = list(log_logistic(), positive),
  ordbeta = list(ordbeta(), pmin(1, pmax(0, 1.5 * b - 0.25))),
  interior = list(ordbeta(), b),
  lower = list(ordbeta(), pmax(0, b - 0.2)),
  upper = list(ordbeta(), pmin(1, b + 0.2)),
  pig = list(pig(), dat$y),
  weibull = list(weibull(), positive)
)

# NCV, QNCV and supplementary scores via nei select BFGS implicitly.
rows <- seq_len(n)
singletons <- list(a = rows, ma = rows, d = rows, md = rows, jackknife = FALSE)
guard <- "BFGS.*single fixed smoothing parameter"
version <- packageVersion("mgcv")
for (name in names(cases)) {
  fam <- cases[[name]][[1L]]
  dat$y <- cases[[name]][[2L]]
  fit <- function(method, ...) {
    # Reduced ordered beta models announce the selected support.
    suppressMessages(gam(y ~ s(x, k = 5), data = dat, family = fam,
                         method = method, sp = 0.25, ...))
  }
  # Earlier restrictions on NCV scores take precedence.
  cv_guard <- if (version == "1.9.4" &&
                  name %in% c("cgamma", "clognormal", "cmp", "gpoisson")) {
    "unavailable with mgcv 1.9-4"
  } else if (name == "gpoisson" && version < "1.9.6") {
    "unavailable before mgcv 1.9-6"
  } else {
    guard
  }
  for (method in c("NCV", "QNCV")) {
    expect_error(fit(method), cv_guard, info = paste(name, method))
  }
  for (method in c("REML", "ML")) {
    expect_error(
      fit(method, optimizer = c("outer", "bfgs")), guard,
      info = paste(name, method, "explicit BFGS")
    )
    expect_error(
      fit(method, nei = singletons), cv_guard,
      info = paste(name, method, "supplementary NCV")
    )
  }
}

# With no cutpoints to estimate, a single fixed penalty is valid.
for (categories in 2:3) {
  dat$y <- if (categories == 2) 1L + (b > 0.45) else ordinal
  fam <- if (categories == 2) cumulative_link(2) else cumulative_link(3, theta = 1.5)
  fit_fixed <- gam(y ~ s(x, k = 5), data = dat, family = fam,
                   method = "NCV", sp = 0.25)
  expect_equal(fit_fixed$family$n.theta, 0)
  expect_true(is.finite(fit_fixed$gcv.ubre))
}

# Two penalties preserve the dimensions of mgcv's mapping even when both
# are fixed. With a mixed pair the other smoothing parameter remains free.
dat$y <- positive
dat$z <- runif(n)
for (sp in list(c(0.25, 0.5), c(0.25, -1))) {
  fit_two <- gam(y ~ s(x, k = 5) + s(z, k = 5), data = dat, family = weibull(),
                 method = "QNCV", sp = sp)
  expect_length(fit_two$sp, sum(sp < 0))
  expect_true(is.finite(fit_two$gcv.ubre))
}
