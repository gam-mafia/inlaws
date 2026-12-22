# Follow-up on the across-the-function interpretation of log(b/a).
# Use the same fits with three estimands and two choices of covariance.
# Rscript --vanilla tools/long-strength/across.R RESULTS [cell IDs]
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
source("tools/long-strength/design.R")
args <- commandArgs(TRUE)
out <- args[1]
ids <- if (length(args) > 1L) args[-1L] else strengths$id
prior <- read.csv(file.path(out, "intervals.csv"))
stopifnot(dir.exists(out), all(ids %in% strengths$id))
q <- qnorm(.975)

# First draw. Fit without the jackknife option to directly check the
# reconstructed model covariances against vcov.gam in both modes.
direct <- function(d, method, y, fit) {
  G <- d$G
  G$y <- G$mf$y <- y
  nei <- if (method != "REML") long_nei(G$family$index$id, G$mf$taxon)
  m <- gam(G = G, method = method, nei = nei)
  stopifnot(is.null(m$long.jackknife), !is.null(m$Vc), !is.null(fit$W))
  delta <- c(
    coef = max(abs(coef(m) - fit$b)),
    conditional = max(abs(vcov(m) - fit$P)),
    unconditional = max(abs(vcov(m, unconditional = TRUE) - (fit$P + fit$W)))
  )
  stopifnot(max(delta) < 1e-7)
  data.frame(amplitude = d$amplitude, mode = d$mode, method, t(delta))
}

evaluate_curve <- function(d, method, batch) {
  fits <- lapply(batch$fits, function(pair) pair[[d$mode]][[method]])
  replay <- direct(d, method, batch$y[[1]], fits[[1]])
  ok <- vapply(
    fits,
    function(f) is.null(f$error) && !is.null(f$W) && all(is.finite(f$W)),
    TRUE
  )
  fits <- fits[ok]
  n <- length(fits)
  k <- ncol(d$X)
  B <- vapply(fits, function(f) f$b - d$beta, numeric(k))
  P <- vapply(fits, function(f) as.vector(f$P), numeric(k * k))
  W <- vapply(fits, function(f) as.vector(f$W), numeric(k * k))
  X <- d$X[seq(2, nrow(d$X), by = 3), , drop = FALSE]
  ref <- which(d$x == .5)
  designs <- list(
    log_ba = X,
    centred_b = sweep(X, 2, colMeans(X)),
    smooth_b = sweep(X[-ref, , drop = FALSE], 2, X[ref, ])
  )
  stats <- points <- rates <- list()
  for (target in names(designs)) {
    L <- designs[[target]]
    x <- if (target == "smooth_b") d$x[-ref] else d$x
    err <- L %*% B
    bias <- rowMeans(err)
    variance <- rowMeans((err - bias)^2) * n / (n - 1)
    # Rows of L2 map vectorised coefficient covariances to Var(L beta).
    L2 <- L[, rep(seq_len(k), k)] * L[, rep(seq_len(k), each = k)]
    for (type in c("model", "model_sp")) {
      se2 <- L2 %*% (if (type == "model_sp") P + W else P)
      stopifnot(all(is.finite(se2)), min(se2) > 0)
      half <- q * sqrt(se2)
      coverage <- abs(err) <= half
      rate <- colMeans(coverage)
      key <- data.frame(
        id = d$id,
        amplitude = d$amplitude,
        method,
        mode = d$mode,
        target,
        type,
        n
      )
      z <- data.frame(
        key,
        coverage = mean(rate),
        mcse = sd(rate) / sqrt(n),
        rms_bias = sqrt(mean(bias^2)),
        rms_sd = sqrt(mean(variance)),
        rms_se = sqrt(mean(se2)),
        width = 2 * mean(half),
        low = min(rowMeans(coverage)),
        high = max(rowMeans(coverage))
      )
      if (target != "centred_b") {
        original_row <- prior[
          prior$id == d$id &
            prior$mode == d$mode &
            prior$method == method &
            prior$target == target &
            prior$type == type,
        ]
        stopifnot(
          nrow(original_row) == 1L,
          original_row$n == n,
          abs(original_row$coverage - z$coverage) < 1e-10,
          abs(original_row$width - z$width) < 1e-9
        )
      }
      stats[[length(stats) + 1L]] <- z
      if (target == "centred_b") {
        rates[[type]] <- data.frame(
          key[rep(1L, n), ],
          replicate = which(ok),
          rate
        )
        points[[type]] <- data.frame(
          key[rep(1L, length(x)), ],
          x,
          truth = drop(L %*% d$beta),
          bias,
          empirical_sd = sqrt(variance),
          rms_se = sqrt(rowMeans(se2)),
          coverage = rowMeans(coverage),
          width = 2 * rowMeans(half)
        )
      }
    }
  }
  list(
    across = do.call(rbind, stats),
    centred = do.call(rbind, points),
    centred_rates = do.call(rbind, rates),
    vcov = replay
  )
}
items <- list()
for (id in ids) {
  for (mode in modes) {
    d <- make_design(strengths[strengths$id == id, ], mode)
    if (mode == "known") {
      batch <- read_cell(out, d)
    }
    for (method in methods3) {
      items[[length(items) + 1L]] <- evaluate_curve(d, method, batch)
    }
  }
}
for (key in names(items[[1]])) {
  tab <- do.call(rbind, lapply(items, "[[", key))
  write.csv(tab, file.path(out, paste0(key, ".csv")), row.names = FALSE)
  if (key == "across") {
    print(
      subset(tab, type == "model_sp" & mode == "estimated" & method != "QNCV"),
      digits = 4
    )
  }
}
