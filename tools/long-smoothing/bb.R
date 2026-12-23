# Known-precision beta-binomial benchmark for the 'extra_c' simulation.
# Run from Inlaws with Rscript --vanilla tools/long-smoothing/bb.R OUTPUT 400 1
# One worker. Generate the identical count vectors with the original seed.
source("tools/long-jackknife-study.R")
scenario <- subset(design, label == "extra_c")
gen <- generate(scenario, reps)
n <- scenario$n
N <- scenario$total
dat <- data.frame(x = seq(0, 1, length.out = n), logphi = log(1.5))
knots <- list(x = seq(0, 1, length.out = 6L))
dat$y <- gen$counts[gen$data$taxon == "c", 1L]
dat$m <- N - dat$y
form <- cbind(y, m) ~ s(x, bs = "cr", k = 6, pc = 0.5)

# Given the count of c the split of b versus a is a separate binomial,
# with no x dependence. The factorisation is exact for this generator.
# Changing the reference from a to a+b only shifts the c intercept.
G <- gam(form, data = dat, family = binomial(), knots = knots, fit = FALSE)
d <- gen$data
d$y <- gen$counts[, 1L]
L <- gam(
  y ~ taxon + s(x, by = v, bs = "cr", k = 6, pc = 0.5),
  data = d,
  family = multinomial_long(d$id, d$taxon),
  fit = FALSE,
  knots = knots
)
stopifnot(
  max(abs(G$X - L$X[d$taxon == "c", -1L])) < 1e-12,
  max(abs(G$S[[1L]] - L$S[[1L]])) < 1e-12
)
# Rotate the design to separate four penalised directions and the two
# unpenalised columns. This makes the limit of infinite penalty explicit.
S <- matrix(0, ncol(G$X), ncol(G$X))
S[-1L, -1L] <- G$S[[1L]]
E <- eigen(S, symmetric = TRUE)
stopifnot(sum(E$values > 1e-8) == 4L)
V <- E$vectors
sval <- E$values[1:4]
Z <- G$X %*% V
truth <- gen$truth
true_contrast <- truth[, 3L] - truth[, 1L]
logmass <- function(y, mu, phi) {
  lchoose(N, y) +
    lbeta(y + phi * mu, N - y + phi * (1 - mu)) -
    lbeta(phi * mu, phi * (1 - mu))
}

# This scalar Laplace REML criterion omits constants common to all penalties.
# H is the negative Hessian of the penalised beta-binomial log likelihood.
# The log determinant of the penalty uses just the four positive eigenvalues.
solve_bb <- function(y, log_sp, phi = 1.5) {
  limit <- is.infinite(log_sp)
  X <- if (limit) Z[, 5:6] else Z
  penalty <- if (limit) c(0, 0) else c(exp(log_sp) * sval, 0, 0)
  b <- numeric(ncol(X))
  loss <- function(b) {
    mu <- plogis(drop(X %*% b))
    if (any(mu <= 0 | mu >= 1)) {
      return(Inf)
    }
    -sum(logmass(y, mu, phi)) + sum(penalty * b^2) / 2
  }
  for (iter in 1:50) {
    eta <- drop(X %*% b)
    mu <- plogis(eta)
    a <- phi * mu
    h <- phi * (1 - mu)
    dm <- phi * mu * (1 - mu)
    g <- digamma(y + a) - digamma(a) - digamma(N - y + h) + digamma(h)
    w <- (trigamma(a) - trigamma(y + a) + trigamma(h) - trigamma(N - y + h)) *
      dm^2 -
      g * dm * (1 - 2 * mu)
    grad <- drop(crossprod(X, g * dm)) - penalty * b
    H <- crossprod(X, w * X) + diag(penalty)
    if (max(abs(grad)) < 1e-8) {
      break
    }
    step <- drop(solve(H, grad))
    if (sum(step * grad) <= 0) {
      step <- grad / sqrt(sum(grad^2))
    }
    t <- 1
    old <- loss(b)
    while (loss(b + t * step) > old + 1e-10 && t > 1e-8) {
      t <- t / 2
    }
    b <- b + t * step
  }
  stopifnot(max(abs(grad)) < 1e-8)
  ch <- chol(H)
  P <- chol2inv(ch)
  value <- loss(b) + sum(log(diag(ch))) - sum(log(penalty[penalty > 0])) / 2
  list(
    value = value,
    log_sp = log_sp,
    mu = mu,
    Vp = P,
    X = X,
    grad = max(abs(grad)),
    beta = drop(V %*% (if (limit) c(rep(0, 4), b) else b)),
    edf = ncol(X) - sum(diag(P) * penalty)
  )
}

# A coarse profile search plus refinement brackets each interior minimum.
# Include the exactly linear fit as a candidate.
select_bb <- function(y) {
  fn <- function(rho) solve_bb(y, rho)$value
  grid <- seq(-10, 18, by = 2)
  scores <- vapply(grid, fn, 0)
  idx <- which(diff(sign(diff(scores))) > 0) + 1L
  minima <- vapply(
    idx,
    function(j) optimize(fn, grid[c(j - 1L, j + 1L)], tol = 1e-5)$minimum,
    0
  )
  candidates <- c(grid[which.min(scores)], minima, Inf)
  score <- vapply(candidates, fn, 0)
  best <- candidates[which.min(score)]
  stopifnot(best > grid[1L])
  solve_bb(y, best)
}

# Both the mean and the variance of the probability difference use the
# estimated split q = p_b/(p_a + p_b). The split is independent of the
# c parameter in the log likelihood. Include its binomial uncertainty.
statistics <- function(mu, var_mu, Y) {
  q <- sum(Y[, 2L]) / sum(Y[, 1:2])
  pred <- cbind((1 - q) * (1 - mu), q * (1 - mu), mu)
  err <- pred[, 3L] - pred[, 1L] - true_contrast
  var_q <- q * (1 - q) / sum(Y[, 1:2])
  radius <- qnorm(.975) * sqrt((2 - q)^2 * var_mu + (1 - mu)^2 * var_q)
  stopifnot(
    all(is.finite(c(pred, err, radius))),
    max(abs(rowSums(pred) - 1)) < 1e-12
  )
  # This is the same working multinomial loss for the mean predictions
  # of every method. It is not the loss of a beta-binomial density.
  data.frame(
    kl = N * sum(truth * log(truth / pred)) / n,
    mse = mean((pred - truth)^2),
    contrast_mse = mean(err^2),
    coverage = mean(abs(err) <= radius),
    width = 2 * mean(radius)
  )
}
one <- function(i) {
  Y <- matrix(gen$counts[, i], ncol = 3, byrow = TRUE)
  dat$y <- Y[, 3L]
  dat$m <- N - dat$y
  B <- select_bb(dat$y)
  unc <- rowSums((B$X %*% B$Vp) * B$X) * (B$mu * (1 - B$mu))^2
  fixed <- data.frame(
    replicate = i,
    method = "known_REML",
    phi = 1.5,
    sp = exp(B$log_sp),
    edf = 1 + B$edf,
    gradient = B$grad,
    warnings = "",
    convergence = "ok",
    error_check = NA_real_,
    statistics(B$mu, unc, Y)
  )
  # Native fits estimate precision by an additional intercept. Exclude
  # that parameter from EDF and add 1 for the fitted b:a split.
  # As in the known-precision fit the first reported intervals condition
  # on the smoothing parameter. Also record native unconditional intervals.
  native <- lapply(c("NCV", "REML"), function(method) {
    notes <- character()
    fit <- withCallingHandlers(
      gam(
        list(form, ~1),
        data = dat,
        family = beta_binomial(),
        method = method,
        knots = knots
      ),
      warning = function(w) {
        notes <<- c(notes, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    p <- fitted(fit)[, 1L]
    phi <- fitted(fit)[1L, 2L]
    stopifnot(max(abs(model.matrix(fit)[, 1:6] - G$X)) < 1e-10)
    # Independent score check at the native estimate of precision.
    ref <- solve_bb(dat$y, log(unname(fit$sp)), phi)
    err <- max(abs(ref$mu - p))
    covmu <- function(uc) {
      P <- vcov(fit, unconditional = uc)[1:6, 1:6]
      rowSums((G$X %*% P) * G$X) * (p * (1 - p))^2
    }
    upper <- statistics(p, covmu(TRUE), Y)
    data.frame(
      replicate = i,
      method = paste0("estimated_", method),
      phi,
      sp = unname(fit$sp),
      edf = 1 + sum(fit$edf[1:6]),
      gradient = ref$grad,
      warnings = paste(unique(c(notes, unlist(fit$warn))), collapse = " | "),
      convergence = fit$outer.info$conv,
      error_check = err,
      statistics(p, covmu(FALSE), Y),
      coverage_sp = upper$coverage,
      width_sp = upper$width
    )
  })
  fixed$coverage_sp <- fixed$width_sp <- NA_real_
  rbind(fixed, native[[1L]], native[[2L]])
}
start <- proc.time()[["elapsed"]]
results <- lapply(seq_len(reps), function(i) {
  if (i %% 25L == 0L) {
    cat(i, "replicate,", round(proc.time()[["elapsed"]] - start, 1), "s\n")
  }
  one(i)
})
ans <- do.call(rbind, results)
write.csv(ans, file.path(out, "bb.csv"), row.names = FALSE)
print(
  do.call(
    rbind,
    lapply(split(ans, ans$method), function(z) {
      c(
        n = nrow(z),
        linear = sum(z$edf < 3.05),
        edf = mean(z$edf),
        phi = median(z$phi),
        kl = mean(z$kl),
        mse = mean(z$mse),
        contrast_mse = mean(z$contrast_mse),
        coverage = mean(z$coverage),
        width = mean(z$width),
        coverage_sp = mean(z$coverage_sp),
        width_sp = mean(z$width_sp),
        warnings = sum(nzchar(z$warnings)),
        outer = sum(!z$convergence %in% c("ok", "full convergence"))
      )
    })
  ),
  digits = 5
)
print(max(ans$error_check, na.rm = TRUE))
