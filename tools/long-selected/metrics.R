rows <- function(z) do.call(rbind, z)
mcse <- function(z) sd(z) / sqrt(length(z))
q <- qnorm(.975)

# Average within each replicate before computing Monte Carlo uncertainty.
summarise <- function(d, method, obj) {
  flags <- obj$flags
  clean <- flags$clean[obj$idx]
  id <- d$id
  errs <- obj$errors
  ref <- obj$ref
  results <- list()
  points <- list()
  per_draw <- list()
  k <- 0L
  for (target in unique(ref$targets)) {
    j <- which(ref$targets == target)
    x <- if (length(j) == 1L) {
      NA_real_
    } else if (length(j) == d$n) {
      d$x
    } else {
      d$x[d$x != .5]
    }
    stopifnot(length(x) == length(j))
    for (type in names(obj$se)) {
      se <- obj$se[[type]][j, , drop = FALSE]
      hit <- abs(errs[j, , drop = FALSE]) <= q * se
      rate <- colMeans(hit)
      width <- 2 * q * colMeans(se)
      ok <- is.finite(rate)
      key <- paste(method, type, target, sep = ".")
      per_draw[[key]] <- data.frame(
        replicate = obj$idx,
        rate,
        width,
        mse = colMeans(errs[j, , drop = FALSE]^2),
        clean
      )
      k <- k + 1L
      if (sum(ok) < 2L) {
        warning("No usable intervals in ", id, " ", key)
        next
      }
      err <- errs[j, ok, drop = FALSE]
      r <- sum(ok)
      bias <- rowMeans(err)
      variance <- rowMeans((err - bias)^2) * r / (r - 1)
      se2 <- rowMeans(se[, ok, drop = FALSE]^2)
      coverage <- rowMeans(hit[, ok, drop = FALSE])
      # Diagnostic only. Centre using the empirical mean at each site.
      centred <- colMeans(abs(err - bias) <= q * se[, ok, drop = FALSE])
      results[[k]] <- data.frame(
        id,
        method,
        target,
        type,
        n = r,
        missing = nrow(flags) - r,
        clean_n = sum(ok & clean),
        coverage = mean(rate[ok]),
        mcse = mcse(rate[ok]),
        clean_coverage = mean(rate[ok & clean]),
        clean_mcse = mcse(rate[ok & clean]),
        mean_centred = mean(centred),
        width = mean(width[ok]),
        width_mcse = mcse(width[ok]),
        low = min(coverage),
        high = max(coverage),
        rms_bias = sqrt(mean(bias^2)),
        rms_sd = sqrt(mean(variance)),
        rms_se = sqrt(mean(se2)),
        rmse = sqrt(mean(err^2))
      )
      points[[k]] <- data.frame(
        id,
        method,
        target,
        type,
        x,
        truth = ref$values[j],
        bias,
        empirical_sd = sqrt(variance),
        rms_se = sqrt(se2),
        coverage,
        mcse = sqrt(coverage * (1 - coverage) / (r - 1)),
        width = 2 * q * rowMeans(se[, ok, drop = FALSE])
      )
    }
  }
  good <- flags[flags$usable, ]
  qtile <- function(x, p) unname(quantile(x, p, na.rm = TRUE))
  stat <- data.frame(
    id,
    method,
    total = nrow(flags),
    errors = sum(!flags$usable),
    warned = sum(nzchar(flags$warning)),
    outer_fail = sum(good$convergence != "full convergence"),
    separated = sum(good$separated, na.rm = TRUE),
    missing_W = sum(!good$have_W),
    clean = sum(good$clean),
    max_step = max(good$step),
    max_grad = max(good$gradient),
    mean_edf = mean(good$edf),
    mean_c = mean(good$edf_c),
    mean_b = mean(good$edf_b),
    median_sp_c = median(good$sp_c),
    p05_c = qtile(good$sp_c, .05),
    p95_c = qtile(good$sp_c, .95),
    median_sp_b = median(good$sp_b),
    p05_b = qtile(good$sp_b, .05),
    p95_b = qtile(good$sp_b, .95),
    linear_c = mean(good$edf_c < 1.05),
    linear_b = mean(good$edf_b < 1.05),
    probability_rmse = sqrt(mean(good$probability_mse)),
    clean_probability_rmse = sqrt(mean(good$probability_mse[good$clean]))
  )
  list(
    flags = flags,
    status = stat,
    intervals = rows(results),
    points = rows(points),
    per_draw = per_draw
  )
}
