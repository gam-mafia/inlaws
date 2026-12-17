source(
  system.file(
    "tinytest",
    "helpers-ordbeta.R",
    package = "inlaws",
    mustWork = TRUE
  ),
  local = TRUE
)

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

# Nonuniform frequency weights are equivalent to replicated observations.
d$freq <- rep(1:3, length.out = nrow(d))
weighted <- gam(
  y ~ x + offset(off),
  data = d,
  weights = freq,
  family = ordbeta(),
  method = "ML"
)
replicated <- gam(
  y ~ x + offset(off),
  data = d[rep(seq_len(nrow(d)), d$freq), ],
  family = ordbeta(),
  method = "ML"
)
expect_close(coef(weighted), coef(replicated), 1e-6)
expect_close(as.numeric(logLik(weighted)), as.numeric(logLik(replicated)), 1e-7)
expect_close(
  sum(residuals(weighted, type = "deviance")^2),
  deviance(weighted),
  1e-6
)

# Smooths, prediction transformations/SEs, offsets and missing values.
set.seed(142)
smooth_data <- data.frame(x = runif(400))
truth <- sin(2 * pi * smooth_data$x)
mu <- plogis(truth)
u <- runif(400)
smooth_data$y <- rbeta(400, mu * 15, (1 - mu) * 15)
smooth_data$y[u < plogis(-1 - truth)] <- 0
smooth_data$y[u > 1 - plogis(truth - 1)] <- 1

# Weighted support reduction survives ordinary and discrete bam initialization.
# Both bam and gam must report likelihood and predictions at the fitted theta.
for (engine in c("gam", "bam", "discrete")) {
  methods <- switch(
    engine,
    gam = c("NCV", "QNCV"),
    bam = c("REML", "ML", "fREML"),
    discrete = c("fREML", "NCV")
  )
  for (method in methods) {
    cv <- smooth_data
    cv$w <- if (method == "fREML") as.numeric(cv$y < 1) else 1
    args <- list(
      formula = y ~ s(x, k = 6),
      family = template,
      data = cv,
      weights = cv$w,
      method = method,
      scale = 1
    )
    if (engine != "gam") {
      args$discrete <- engine == "discrete"
    }
    fm <- suppressMessages(do.call(
      get(if (engine == "gam") "gam" else "bam"),
      args
    ))
    expect_true(fm$converged, info = paste("engine", engine, "method", method))
    expect_identical(
      fm$method,
      method,
      info = paste("engine", engine, "method", method)
    )
    expect_identical(
      fm$family$mode,
      if (method == "fREML") "lower" else "full",
      info = paste("engine", engine, "method", method)
    )
    expect_close(
      as.numeric(logLik(fm)),
      -sum(fm$family$dev.resids(fm$y, fitted(fm), fm$prior.weights)) / 2,
      info = paste("engine", engine, "method", method)
    )
    pdata <- cv[1:6, "x", drop = FALSE]
    actual <- predict(fm, pdata, type = "response", se.fit = TRUE)
    reference <- predict_ordbeta(fm, pdata, se.fit = TRUE)
    link <- predict(fm, pdata, type = "link", se.fit = TRUE)
    pars <- fm$family$getTheta(TRUE)
    expect_identical(
      dim(actual$fit),
      c(nrow(pdata), 5L),
      info = paste("engine", engine, "method", method)
    )
    expect_identical(
      dim(actual$se.fit),
      dim(actual$fit),
      info = paste("engine", engine, "method", method)
    )
    expect_close(
      actual$fit,
      response_values(link$fit, pars),
      info = paste("engine", engine, "method", method)
    )
    step <- 1e-5
    slope <- (response_values(link$fit + step, pars) -
      response_values(link$fit - step, pars)) /
      (2 * step)
    expect_close(
      actual$se.fit,
      abs(slope) * as.numeric(link$se.fit),
      info = paste("engine", engine, "method", method)
    )
    expect_close(
      actual$fit[, 5L],
      reference$fit,
      info = paste("engine", engine, "method", method)
    )
    expect_close(
      actual$se.fit[, 5L],
      reference$se.fit,
      info = paste("engine", engine, "method", method)
    )
    expect_close(
      template$getTheta(),
      c(log(10), -1, log(2)),
      info = paste("engine", engine, "method", method)
    )
  }
}

# For this mixture of endpoint masses and a varying interior mean, the
# ordinary bam iteration with unmodified Fisher steps can oscillate.
set.seed(72393)
oscillating <- data.frame(x = runif(100))
prob <- plogis(-0.8 + 1.3 * sin(2 * pi * oscillating$x))
oscillating$y <- ifelse(
  runif(100) < 0.2,
  0,
  ifelse(runif(100) < 0.3, 1, rbeta(100, 4 * prob, 4 * (1 - prob)))
)
stable <- withCallingHandlers(
  bam(
    y ~ s(x, k = 5),
    family = ordbeta(),
    data = oscillating,
    method = "fREML",
    scale = 1
  ),
  warning = function(w) stop(conditionMessage(w), call. = FALSE)
)
reference <- gam(
  y ~ s(x, k = 5),
  family = ordbeta(),
  data = oscillating,
  method = "REML"
)
expect_close(as.numeric(logLik(stable)), as.numeric(logLik(reference)), .002)
