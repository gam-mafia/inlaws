# The two Stage 3 smooths with varying signal on log(b/a).
source("tools/long-selected/design.R")
source("tools/long-selected/analyse.R")

strengths <- data.frame(
  id = c("b04", "b02", "b01", "b06"),
  amplitude = c(.4, .2, .1, .6),
  seed = c(754104L, 754102L, 754101L, 754106L)
)
modes <- c("known", "estimated")

# The public family expects both predictors to have coefficients.
# For this experiment the second predictor is exactly an offset.
prepare_known <- function(G) {
  stopifnot(
    !length(attr(G$X, "lpi")[[2L]]),
    length(G$offset[[2L]]) == nrow(G$X),
    all(G$offset[[2L]] == log(12))
  )
  validate <- getFromNamespace(".long_validate", "inlaws")
  check_rank <- getFromNamespace(".long_check_rank", "inlaws")
  check_rank(G, validate(G))
}

make_design <- function(s, mode) {
  stopifnot(nrow(s) == 1L, mode %in% modes)
  ref <- settings[settings$id == "dm_two61", ]
  ref$n <- 241L
  d <- study_design(ref)
  d$id <- s$id
  d$seed <- s$seed
  d$mode <- mode
  d$amplitude <- s$amplitude
  knots <- seq(0, 1, length.out = 6)
  curve <- splinefun(knots, cos(2 * pi * knots), method = "natural")(d$x)
  eta <- cbind(0, -0.1 + d$amplitude * curve, log(d$truth[, 3] / d$truth[, 1]))
  d$truth <- exp(eta) / rowSums(exp(eta))
  if (mode == "known") {
    g <- d$G$mf
    g$id <- d$G$family$index$id
    g$log_phi <- log(12)
    G <- gam(
      list(d$G$formula[[1L]], ~ 0 + offset(log_phi)),
      data = g,
      family = dirmult_long(g$id, g$taxon),
      knots = list(x = knots),
      fit = FALSE
    )
    # mgcv 1.9-5 indexes an empty block as (p + 1):p. Check the
    # actual columns and offsets before setting the block to integer(0).
    jj <- attr(G$X, "lpi")
    stopifnot(
      G$nsdf[2L] == 0L,
      length(jj) == 2L,
      identical(jj[[1L]], seq_len(ncol(G$X))),
      all(G$offset[[2L]] == log(12)),
      ncol(G$X) + 1L == ncol(d$X),
      max(abs(G$X - d$X[, jj[[1L]]])) < 1e-12
    )
    attr(G$X, "lpi")[[2L]] <- integer()
    G$family$prepare.fit <- prepare_known
    d$G <- G
    d$fixed_phi <- 12
    d$X <- G$X
    d$R <- numeric(ncol(d$X))
    d$beta <- qr.solve(d$X, c(t(eta)))
  } else {
    d$beta <- qr.solve(rbind(d$X, d$R), c(t(eta), log(12)))
  }
  stopifnot(max(abs(d$X %*% d$beta - c(t(eta)))) < 1e-10, length(d$G$sp) == 2L)
  d
}

# Use Stage 3's fitted covariance components. Check that the fixed
# predictor is retained on every row, including whole-group deletions.
record_fit <- function(m, mode) {
  if (mode == "known") {
    stopifnot(all(m$linear.predictors[, 2L] == log(12)), length(coef(m)) == 12L)
    if (m$method != "REML") {
      cv <- attr(m$NCV, "eta.cv")
      dc <- attr(m$NCV, "deta.cv")
      rows <- seq_len(nrow(cv))
      stopifnot(
        nrow(cv) == 723L,
        all(cv[, 2L] == log(12)),
        nrow(dc) == 2L * nrow(cv),
        all(dc[rows + nrow(cv), ] == 0)
      )
    }
  }
  extract(m)
}
