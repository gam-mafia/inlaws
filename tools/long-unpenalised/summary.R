# Replicated sampling summaries. Independent simulated data sets are the
# units of analysis, including for uncertainty in the covariance comparison.
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
source(file.path(here, "support.R"))
out <- commandArgs(TRUE)[1]
rows <- function(x) do.call(rbind, x)
mcse <- function(x) sd(x) / sqrt(length(x))

measure <- function(estimate, se, truth, parameter, location = "coefficient") {
  usable <- is.finite(estimate) & is.finite(se) & se > 0
  err <- estimate[usable] - truth
  se <- se[usable]
  z <- err / se
  hit <- function(q) abs(z) <= qnorm(0.5 + q / 2)
  interval <- function(q) unname(quantile(z, q, na.rm = TRUE))
  lower <- estimate[usable] - qnorm(.975) * se
  upper <- estimate[usable] + qnorm(.975) * se
  transform <- switch(parameter, logit_c = plogis, log_phi = exp, identity)
  width <- if (location == "coefficient") {
    upper - lower
  } else {
    transform(upper) - transform(lower)
  }
  data.frame(
    location = location,
    parameter = parameter,
    truth = unname(truth),
    n = length(z),
    invalid = sum(!usable),
    mean = mean(estimate[usable]),
    bias = mean(err),
    bias_mcse = mcse(err),
    rmse = sqrt(mean(err^2)),
    empirical_sd = sd(err),
    median_width95 = median(width),
    mean_se = mean(se),
    rms_se = sqrt(mean(se^2)),
    se_ratio = sqrt(mean(se^2)) / sd(err),
    z_mean = mean(z),
    z_sd = sd(z),
    z025 = interval(.025),
    z975 = interval(.975),
    coverage90 = mean(hit(.90)),
    mcse90 = mcse(hit(.90)),
    coverage95 = mean(hit(.95)),
    mcse95 = mcse(hit(.95)),
    coverage99 = mean(hit(.99)),
    mcse99 = mcse(hit(.99)),
    miss_low = mean(z < -qnorm(.975)),
    miss_high = mean(z > qnorm(.975))
  )
}

# Compare every covariance element, allowing the variance estimate and
# empirical cross product from a given draw to be dependent.
covariance <- function(beta, V) {
  b <- scale(beta, scale = FALSE)
  covb <- cov(beta)
  observed_sd <- sqrt(diag(covb))
  nm <- colnames(beta)
  pairs <- which(lower.tri(covb, diag = TRUE), arr.ind = TRUE)
  rows(lapply(seq_len(nrow(pairs)), function(k) {
    i <- pairs[k, 1]
    j <- pairs[k, 2]
    product <- b[, i] * b[, j] * nrow(b) / (nrow(b) - 1)
    delta <- V[i, j, ] - product
    denom <- observed_sd[i] * observed_sd[j]
    data.frame(
      i = nm[i],
      j = nm[j],
      empirical = covb[i, j],
      estimated = mean(V[i, j, ]),
      difference = mean(delta),
      mcse = mcse(delta),
      scaled = mean(delta) / denom,
      scaled_mcse = mcse(delta) / denom
    )
  }))
}

# Delta-method uncertainty at the left endpoint, centre and right endpoint.
# For concentration report both raw Wald and log-scale inference. Exponentiating
# log-scale endpoints gives the same coverage as on the log scale.
predictions <- function(d, beta, V) {
  q <- nrow(beta)
  p <- ncol(beta)
  Vmat <- matrix(V, nrow = p * p)
  se <- function(D) {
    # Coefficient Jacobian D has one row per replicate.
    variance <- numeric(q)
    for (j in seq_len(p)) {
      cols <- (j - 1L) * p + seq_len(p)
      variance <- variance + D[, j] * rowSums(D * t(Vmat[cols, , drop = FALSE]))
    }
    sqrt(pmax(0, variance))
  }
  rows(lapply(c(1L, (d$n + 1L) %/% 2L, d$n), function(i) {
    tag <- paste0("x=", d$x[i])
    Xb <- matrix(d$Xb[i, ], q, p, byrow = TRUE)
    Xc <- matrix(d$Xc[i, ], q, p, byrow = TRUE)
    lp <- cbind(0, rowSums(beta * Xb), rowSums(beta * Xc))
    u <- exp(lp - apply(lp, 1, max))
    probs <- u / rowSums(u)
    centre <- probs[, 2] * Xb + probs[, 3] * Xc
    A <- -probs[, 1] * centre
    B <- probs[, 2] * (Xb - centre)
    C <- probs[, 3] * (Xc - centre)
    truth <- d$p[i, ]
    # A marginal binary logit for c is different from the model's c:a log odds.
    lc <- lp[, 3] - pmax(lp[, 2], 0) - log1p(exp(-abs(lp[, 2])))
    L <- Xc - plogis(lp[, 2]) * Xb
    ans <- rbind(
      measure(probs[, 1], se(A), truth[1], "p_a", tag),
      measure(probs[, 2], se(B), truth[2], "p_b", tag),
      measure(probs[, 3], se(C), truth[3], "p_c", tag),
      measure(lc, se(L), qlogis(truth[3]), "logit_c", tag),
      measure(
        probs[, 2] - probs[, 1],
        se(B - A),
        truth[2] - truth[1],
        "b-a",
        tag
      ),
      measure(
        probs[, 3] - probs[, 1],
        se(C - A),
        truth[3] - truth[1],
        "c-a",
        tag
      )
    )
    if (d$dm) {
      Z <- matrix(d$Z[i, ], q, p, byrow = TRUE)
      logphi <- rowSums(beta * Z)
      std <- se(Z)
      ans <- rbind(
        ans,
        measure(logphi, std, log(d$phi[i]), "log_phi", tag),
        measure(exp(logphi), std * exp(logphi), d$phi[i], "phi", tag)
      )
    }
    ans
  }))
}

summary_one <- function(z, d, index, group) {
  b <- z$beta[index, , drop = FALSE]
  V <- z$V[,, index, drop = FALSE]
  coef <- rows(lapply(seq_len(ncol(b)), function(j) {
    measure(b[, j], sqrt(V[j, j, ]), d$beta[j], colnames(b)[j])
  }))
  label <- function(x) {
    data.frame(id = d$id, subset = group, x, row.names = NULL)
  }
  list(
    targets = label(rbind(coef, predictions(d, b, V))),
    covariance = label(covariance(b, V))
  )
}

summarise <- function(path) {
  z <- readRDS(path)
  d <- design_data(z$setting)
  flags <- cbind(z$flags, support_check(d, z$setting, nrow(z$flags)))
  flags$valid <- !nzchar(flags$error)
  flags$clean <- flags$valid & !nzchar(flags$warning)
  finite <- summary_one(z, d, flags$valid, "finite")
  clean <- if (all(flags$valid == flags$clean)) {
    lapply(finite, function(x) {
      x$subset <- "clean"
      x
    })
  } else {
    summary_one(z, d, flags$clean, "clean")
  }
  stable <- if (!any(flags$clean & flags$separated)) {
    lapply(clean, function(x) {
      x$subset <- "screened"
      x
    })
  } else {
    summary_one(z, d, flags$clean & !flags$separated, "screened")
  }
  list(
    targets = rbind(finite$targets, clean$targets, stable$targets),
    covariance = rbind(finite$covariance, clean$covariance, stable$covariance),
    flags = flags,
    status = data.frame(
      id = d$id,
      reps = nrow(flags),
      errors = sum(!flags$valid),
      warned = sum(nzchar(flags$warning)),
      empty = sum(flags$empty),
      clean = sum(flags$clean),
      separated = sum(flags$separated),
      separated_clean = sum(flags$separated & flags$clean)
    )
  )
}

files <- list.files(out, pattern = "^fits_.*[.]rds$", full.names = TRUE)
stopifnot(length(files) > 0L)
ans <- lapply(files, summarise)
for (name in names(ans[[1]])) {
  write.csv(
    rows(lapply(ans, "[[", name)),
    file.path(out, paste0(name, ".csv")),
    row.names = FALSE
  )
}
write.csv(
  settings[settings$id %in% vapply(ans, function(z) z$status$id, ""), ],
  file.path(out, "design.csv"),
  row.names = FALSE
)
