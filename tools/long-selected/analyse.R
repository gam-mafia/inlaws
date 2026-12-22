# Read the saved fits, verify the pairing and compute predictions in the
# original coefficient basis. Arrays use sites in rows and replicates in columns.
read_cell <- function(out, d) {
  paths <- list.files(
    out,
    pattern = paste0("^", d$id, "_[0-9]+[.]rds$"),
    full.names = TRUE
  )
  stopifnot(length(paths) > 0)
  batches <- lapply(paths, readRDS)
  get_all <- function(key) do.call(c, lapply(batches, "[[", key))
  y <- get_all("y")
  fits <- get_all("fits")
  stopifnot(
    identical(get_all("idx"), seq_along(fits)),
    length(y) == length(fits)
  )
  set.seed(d$seed)
  for (i in seq_along(y)) {
    stopifnot(identical(y[[i]], draw(d)))
  }
  list(y = y, fits = fits)
}

# Evaluate the score independently of the family callbacks to quantify
# any remaining coefficient step at the selected smoothing parameters.
remaining <- function(d, fit, y, p) {
  prob <- c(t(p))
  if (d$dm) {
    # In a known-concentration experiment R is zero and phi is fixed.
    phi <- if (is.null(d$fixed_phi)) exp(sum(d$R * fit$b)) else d$fixed_phi
    a <- phi * prob
    u <- a * (digamma(y + a) - digamma(a))
    residual <- u - prob * rep(colSums(matrix(u, 3)), each = 3)
    phi_score <- sum(u) - d$n * phi * (digamma(d$N + phi) - digamma(phi))
    score <- drop(crossprod(d$X, residual)) + d$R * phi_score
  } else {
    score <- drop(crossprod(d$X, y - d$N * prob))
  }
  for (j in seq_along(fit$sp)) {
    S <- d$G$S[[j]]
    k <- d$G$off[j] - 1L + seq_len(ncol(S))
    score[k] <- score[k] - fit$sp[j] * drop(S %*% fit$b[k])
  }
  max(abs(fit$P %*% score))
}

# The anchor is an exact constraint, with no uncertainty in the smooth.
# Omit that point for smooth-only coverage. Retain it for whole log ratios.
prediction <- function(d, b) {
  t <- targets(d, b)
  eta <- matrix(drop(d$X %*% b), ncol = 3, byrow = TRUE)
  prob <- exp(eta) / rowSums(exp(eta))
  x <- d$x
  anchor <- which(x == 0.5)
  result <- list(
    log_ca = t$value[, 1],
    p_c = t$value[, 2],
    diff_ca = t$value[, 3]
  )
  L <- t$L
  for (j in if (d$two) c(3, 2) else 3) {
    X <- d$X[seq(j, nrow(d$X), by = 3), , drop = FALSE]
    if (j == 2) {
      L <- rbind(L, X)
      result$log_ba <- eta[, j]
    }
    effect <- sweep(X[-anchor, , drop = FALSE], 2, X[anchor, ])
    result[[paste0("smooth_", letters[j])]] <- drop(effect %*% b)
    L <- rbind(L, effect)
  }
  if (d$dm && is.null(d$fixed_phi)) {
    result$log_phi <- sum(d$R * b)
    L <- rbind(L, d$R)
  }
  list(
    values = unlist(result, use.names = FALSE),
    L = L,
    prob = prob,
    targets = rep(names(result), lengths(result))
  )
}

fit_flags <- function(d, method, fits) {
  field <- function(key, default = NA_real_, j = 1L) {
    vapply(
      fits,
      function(f) {
        x <- f[[key]]
        if (length(x) < j) default else x[j]
      },
      default
    )
  }
  ans <- data.frame(
    id = d$id,
    method,
    replicate = seq_along(fits),
    error = field("error", ""),
    warning = field("warning", ""),
    convergence = field("conv", ""),
    separated = field("separated", NA),
    iterations = field("iter"),
    gradient = field("grad"),
    sp_c = field("sp"),
    sp_b = field("sp", j = 2L),
    edf = field("edf"),
    edf_c = field("smooth"),
    edf_b = field("smooth", j = 2L),
    have_W = vapply(
      fits,
      function(f) !is.null(f$W) && all(is.finite(f$W)),
      TRUE
    ),
    alpha_probability = field("alpha")
  )
  ans$usable <- !nzchar(ans$error)
  ans$clean <- with(
    ans,
    usable &
      !nzchar(warning) &
      convergence == "full convergence" &
      !is.na(separated) &
      !separated
  )
  ans
}

evaluate <- function(d, method, batch) {
  fits <- lapply(batch$fits, "[[", method)
  flags <- fit_flags(d, method, fits)
  ref <- prediction(d, d$beta)
  idx <- which(flags$usable)
  n <- length(ref$values)
  stopifnot(length(idx) > 1)
  types <- names(covariances(fits[[idx[1]]]))
  single <- function(i) {
    f <- fits[[i]]
    z <- prediction(d, f$b)
    Vs <- covariances(f)
    se <- vapply(
      types,
      function(k) {
        V <- Vs[[k]]
        if (is.null(V) || any(!is.finite(V))) {
          return(rep(NA_real_, n))
        }
        var <- rowSums((z$L %*% V) * z$L)
        if (any(!is.finite(var)) || any(var <= 0)) {
          return(rep(NA_real_, n))
        }
        sqrt(var)
      },
      numeric(n)
    )
    c(
      mse = mean((z$prob - d$truth)^2),
      step = remaining(d, f, batch$y[[i]], z$prob),
      alpha = if (is.null(f$J)) {
        NA_real_
      } else {
        sum(diag(getFromNamespace("pdef", "mgcv")(f$J))) / sum(diag(f$E))
      },
      z$values - ref$values,
      se
    )
  }
  a <- vapply(idx, single, numeric(3 + n * (1 + length(types))))
  flags[idx, c("probability_mse", "step", "alpha_coefficient")] <- t(a[
    1:3,
    ,
    drop = FALSE
  ])
  errors <- a[3 + seq_len(n), , drop = FALSE]
  se <- setNames(
    lapply(seq_along(types), function(k) {
      a[3 + n * k + seq_len(n), , drop = FALSE]
    }),
    types
  )
  list(flags = flags, errors = errors, se = se, idx = idx, ref = ref)
}
