# Run from the repository root. Reuse the Stage 2 generator verbatim.
source("tools/long-fixed-penalty/design.R")
methods3 <- c("REML", "NCV", "QNCV")
settings <- expand.grid(
  model = c("mn", "dm"),
  scenario = c("curve61", "two61", "curve241"),
  stringsAsFactors = FALSE
)
settings$id <- with(settings, paste(model, scenario, sep = "_"))
settings$n <- ifelse(settings$scenario == "curve241", 241L, 61L)
settings$seed <- with(
  settings,
  753100L +
    10L * (model == "dm") +
    match(scenario, c("curve61", "curve241", "linear61", "two61"))
)

study_design <- function(s) {
  d <- design(s$model, s$n)
  d$two <- s$scenario == "two61"
  if (d$two) {
    knots <- seq(0, 1, length.out = 6)
    b <- splinefun(knots, cos(2 * pi * knots), method = "natural")(d$x)
    eta <- cbind(0, -0.1 + 0.4 * b, log(d$truth[, 3] / d$truth[, 1]))
    d$truth <- exp(eta) / rowSums(exp(eta))
    g <- data.frame(
      id = rep(seq_len(d$n), each = 3),
      taxon = factor(rep(letters[1:3], d$n)),
      x = rep(d$x, each = 3),
      v = rep(c(0, 0, 1), d$n),
      u = rep(c(0, 1, 0), d$n),
      y = 1
    )
    f <- y ~ taxon +
      s(x, by = v, bs = "cr", k = 6, pc = 0.5) +
      s(x, by = u, bs = "cr", k = 6, pc = 0.5)
    if (d$dm) {
      f <- list(f, ~1)
    }
    d$G <- gam(
      f,
      data = g,
      family = d$G$family,
      method = "REML",
      knots = list(x = knots),
      fit = FALSE
    )
    d$X <- d$G$X
    d$R <- numeric(ncol(d$X))
    if (d$dm) {
      j <- attr(d$X, "lpi")[[2]]
      d$R[j] <- 1
      d$X[, j] <- 0
    }
    d$S <- NULL
    d$beta <- qr.solve(rbind(d$X, d$R), c(t(eta), if (d$dm) log(12) else 0))
    stopifnot(
      length(d$G$sp) == 2,
      max(abs(d$X %*% d$beta - c(t(eta)))) < 1e-10,
      abs(sum(d$R * d$beta) - if (d$dm) log(12) else 0) < 1e-10
    )
  }
  d$id <- s$id
  d$seed <- s$seed
  d$nei <- long_nei(
    d$G$family$index$id,
    factor(rep(letters[1:3], d$n)),
    jackknife = TRUE,
    jackknife_scale = "probability"
  )
  d
}

# One fit per selector. Only the post-fit null optimisation is omitted.
setup <- function(d) {
  G <- d$G
  if (d$dm) {
    finish <- G$family$finish
    environment(finish) <- list2env(
      list(.dirmult_null = function(...) NA_real_),
      parent = environment(finish)
    )
    G$family$finish <- finish
  }
  G
}

# Vp and Vc in a jackknife fit already contain the adjustment. Undo it
# before constructing the other variants in the same coefficient basis.
extract <- function(m) {
  cv <- m$method %in% c("NCV", "QNCV")
  P <- if (cv) attr(m$Ve, "Vp") else m$Vp
  J <- if (cv) long_jackknife_covariance(m)
  W <- if (!is.null(m$Vc) && !is.null(m$V.sp)) m$Vc - m$Vp
  stopifnot(is.matrix(P), all(is.finite(c(coef(m), m$sp, P))), all(m$sp > 0))
  list(
    b = as.numeric(coef(m)),
    sp = as.numeric(m$sp),
    edf = sum(m$edf),
    smooth = vapply(
      m$smooth,
      function(sm) sum(m$edf[sm$first.para:sm$last.para]),
      0
    ),
    P = P,
    E = unname(m$Ve),
    J = J,
    alpha = attr(m$Ve, "inv.learn"),
    W = W,
    Vsp = m$V.sp,
    conv = m$outer.info$conv,
    iter = m$outer.info$iter,
    grad = max(abs(m$outer.info$grad)),
    separated = m$long.separated
  )
}

covariances <- function(f) {
  covs <- list(model = f$P)
  if (!is.null(f$J)) {
    J0 <- getFromNamespace("pdef", "mgcv")(f$J)
    a <- sum(diag(J0)) / sum(diag(f$E))
    covs$coefficient <- J0 + a * (f$P - f$E)
    covs$probability <- f$J + f$alpha * (f$P - f$E)
  }
  adjusted <- lapply(covs, function(v) if (!is.null(f$W)) v + f$W)
  names(adjusted) <- paste0(names(covs), "_sp")
  c(covs, adjusted, if (!is.null(f$J)) list(raw = f$J))
}
