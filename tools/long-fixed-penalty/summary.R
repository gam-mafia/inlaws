# Report coverage using independent data sets as Monte Carlo units.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
out <- commandArgs(TRUE)[1]
paths <- list.files(out, pattern = "^fits_.*[.]rds$", full.names = TRUE)
stopifnot(length(paths) == 14L)
mcse <- function(x) sd(x) / sqrt(length(x))
rows <- function(x) do.call(rbind, x)
q <- qnorm(.975)

predictors <- function(d, beta) {
  t <- targets(d, beta)
  values <- c(t$value)
  L <- t$L
  if (d$dm) {
    values <- c(values, sum(d$R * beta))
    L <- rbind(L, d$R)
  }
  list(values = values, L = L)
}

coverage <- function(id, target, type, idx, sites, err, centre, variance) {
  se <- sqrt(variance[idx, , drop = FALSE])
  truth <- abs(err[idx, , drop = FALSE]) <= q * se
  shifted <- abs(centre[idx, , drop = FALSE]) <= q * se
  a <- colMeans(truth)
  b <- colMeans(shifted)
  list(
    summary = data.frame(
      id,
      target,
      type,
      coverage = mean(a),
      mcse = mcse(a),
      population_coverage = mean(b),
      population_mcse = mcse(b),
      gap = mean(b - a),
      gap_mcse = mcse(b - a),
      width = 2 * q * mean(se)
    ),
    sites = data.frame(
      id,
      target,
      type,
      x = sites,
      coverage = rowMeans(truth),
      population_coverage = rowMeans(shifted)
    )
  )
}

cell <- function(path) {
  z <- readRDS(path)
  d <- design(z$model, z$n, z$shape)
  ref <- z$ref
  id <- z$id
  flags <- z$flags
  # The raw edf field, like vp and ve, records the absolute check error.
  # Compute the fitted EDF separately from trace(I - Vp P).
  names(flags)[names(flags) == "edf"] <- "edf_error"
  good <- which(!nzchar(flags$error))
  r <- length(good)
  stopifnot(r > 1)
  t0 <- predictors(d, d$beta)
  pop <- predictors(d, ref$b)
  penalty_bias <- pop$values - t0$values
  oracle_var <- rowSums((pop$L %*% ref$V) * pop$L)
  actual <- vapply(
    good,
    function(i) {
      est <- predictors(d, z$b[i, ])
      L <- est$L
      c(
        est$values,
        rowSums((L %*% z$Vp[,, i]) * L),
        rowSums((L %*% z$Ve[,, i]) * L)
      )
    },
    numeric(3 * length(oracle_var))
  )
  j <- seq_along(oracle_var)
  est <- actual[j, , drop = FALSE]
  Vp <- actual[j + length(j), , drop = FALSE]
  Ve <- actual[j + 2 * length(j), , drop = FALSE]
  stopifnot(all(is.finite(actual)), all(Vp > 0), all(Ve > 0))
  err <- est - t0$values
  centre <- est - pop$values
  sampling <- (est - rowMeans(est))^2 * r / (r - 1)
  indices <- split(
    seq_len(3 * d$n),
    rep(c("log_ca", "p_c", "diff_ca"), each = d$n)
  )
  if (d$dm) {
    indices$log_phi <- length(j)
  }
  tab <- lapply(names(indices), function(target) {
    idx <- indices[[target]]
    x <- if (length(idx) == 1) NA_real_ else d$x
    se2 <- function(z) colMeans(z[idx, , drop = FALSE])
    samp <- se2(sampling)
    # Delta method for RMS SE / empirical SD, paired by data set.
    ratio <- function(var) {
      v <- se2(var)
      value <- sqrt(mean(v) / mean(samp))
      c(value, value / 2 * mcse(v / mean(v) - samp / mean(samp)))
    }
    oracle_sd <- sqrt(mean(oracle_var[idx]))
    emp <- sqrt(mean(samp))
    rel <- oracle_sd / emp
    ve <- ratio(Ve)
    vp <- ratio(Vp)
    summary <- data.frame(
      id,
      target,
      rms_bias = sqrt(mean(rowMeans(err)[idx]^2)),
      rms_penalty = sqrt(mean(penalty_bias[idx]^2)),
      rms_remainder = sqrt(mean(rowMeans(centre)[idx]^2)),
      rmse = sqrt(mean(se2(err^2))),
      empirical_sd = emp,
      oracle_sd,
      oracle_ratio = rel,
      oracle_mcse = rel / 2 * mcse(samp) / mean(samp),
      ve_ratio = ve[1],
      ve_mcse = ve[2],
      vp_ratio = vp[1],
      vp_mcse = vp[2]
    )
    points <- data.frame(
      id,
      target,
      x,
      truth = t0$values[idx],
      population = pop$values[idx],
      penalty_bias = penalty_bias[idx],
      bias = rowMeans(err)[idx],
      bias_mcse = sqrt(rowMeans(sampling)[idx] / r),
      empirical_sd = sqrt(rowMeans(sampling)[idx]),
      oracle_sd = sqrt(oracle_var[idx]),
      ve = sqrt(rowMeans(Ve)[idx]),
      vp = sqrt(rowMeans(Vp)[idx])
    )
    p <- coverage(id, target, "Vp", idx, x, err, centre, Vp)
    e <- coverage(id, target, "Ve", idx, x, err, centre, Ve)
    list(
      summary = summary,
      points = points,
      intervals = rbind(p$summary, e$summary),
      coverage = rbind(p$sites, e$sites)
    )
  })
  b <- z$b[good, , drop = FALSE]
  empirical <- cov(b)
  p <- ncol(b)
  nm <- c("b", "c", paste0("smooth", 1:5), if (d$dm) "log_phi")
  ij <- which(upper.tri(empirical, diag = TRUE), arr.ind = TRUE)
  delta <- sweep(b, 2, colMeans(b))
  cross <- delta[, ij[, 1]] * delta[, ij[, 2]] * r / (r - 1)
  a <- apply(z$Vp[,, good, drop = FALSE], 1:2, mean)
  e <- apply(z$Ve[,, good, drop = FALSE], 1:2, mean)
  covariance <- data.frame(
    id,
    term1 = nm[ij[, 1]],
    term2 = nm[ij[, 2]],
    empirical = empirical[ij],
    mcse = apply(cross, 2, mcse),
    oracle = ref$V[ij],
    vp = a[ij],
    ve = e[ij],
    population_vp = ref$Vp[ij],
    population_ve = ref$Ve[ij]
  )
  coefficients <- data.frame(
    id,
    term = nm,
    truth = d$beta,
    population = ref$b,
    estimate = colMeans(b),
    bias = colMeans(b) - d$beta,
    bias_mcse = sqrt(diag(empirical) / r),
    empirical_sd = sqrt(diag(empirical)),
    oracle_sd = sqrt(diag(ref$V)),
    ve = sqrt(diag(e)),
    vp = sqrt(diag(a))
  )
  maxerr <- function(k) max(flags[[k]][good])
  status <- data.frame(
    id,
    seed = z$seed,
    model = d$model,
    n = d$n,
    shape = d$shape,
    lambda = ref$lambda,
    n_fit = nrow(flags),
    errors = nrow(flags) - r,
    warnings = sum(nzchar(flags$warning)),
    separated = sum(flags$separated[good]),
    indefinite = sum(flags$min_info[good] <= 0),
    max_step = maxerr("step"),
    max_vp = maxerr("vp"),
    max_ve = maxerr("ve"),
    max_edf = maxerr("edf_error"),
    pop_edf = ref$edf,
    mean_edf = p - ref$lambda * sum(a * d$S),
    pop_score = ref$score
  )
  results <- lapply(names(tab[[1]]), function(k) rows(lapply(tab, "[[", k)))
  names(results) <- names(tab[[1]])
  c(
    results,
    list(
      status = status,
      flags = flags,
      covariance = covariance,
      coefficients = coefficients
    )
  )
}

cells <- lapply(paths, cell)
for (name in names(cells[[1]])) {
  data <- rows(lapply(cells, "[[", name))
  write.csv(data, file.path(out, paste0(name, ".csv")), row.names = FALSE)
  if (name == "intervals") {
    print(subset(data, target == "log_ca" & type == "Vp"), digits = 4)
  }
}
