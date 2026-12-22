# From the Inlaws checkout, run Rscript --vanilla tools/long-smoothing/verify.R OUTPUT 400 1
# Compare genuine mgcv refits with both single-step criteria at fixed penalties.
source("tools/long-jackknife-study.R")
stopifnot(workers == 1, reps >= 4L)
s <- subset(design, label == "extra_c")
g <- generate(s, reps)
d <- g$data
d$y <- g$counts[, 1L]
d$w <- 1
form <- y ~ taxon + s(x, by = v, bs = "cr", k = 6, pc = 0.5)
G <- gam(
  form,
  data = d,
  weights = w,
  family = multinomial_long(d$id, d$taxon),
  knots = list(x = seq(0, 1, length.out = 6)),
  method = "NCV",
  fit = FALSE
)
nei <- long_nei(d$id, d$taxon)
stopifnot(all(nei$d == seq_len(nrow(d))))
ctrl <- gam.control(epsilon = 2e-8)
# These replicates cover moderate, almost-linear and more flexible NCV fits.
# Original total EDF in the simulation were 4.63, 3.00 and 5.68 respectively.
verify <- function(i, sp) {
  G$y <- G$mf$y <- g$counts[, i]
  ncv <- gam(G = G, sp = sp, nei = nei, method = "NCV", control = ctrl)
  qncv <- gam(G = G, sp = sp, nei = nei, method = "QNCV", control = ctrl)
  delta <- attr(ncv$NCV, "eta.cv")
  stopifnot(
    !length(ncv$warn),
    !length(qncv$warn),
    length(delta) == nrow(d),
    max(abs(delta - attr(qncv$NCV, "eta.cv"))) < 1e-8
  )
  S <- matrix(0, ncol(G$X), ncol(G$X))
  ind <- G$off[1] - 1 + seq_len(nrow(G$S[[1L]]))
  S[ind, ind] <- sp * G$S[[1L]]
  softmax <- function(x) exp(x - max(x)) / sum(exp(x - max(x)))
  refit <- function(j) {
    held <- d$id == j
    # Keep fixed knots, original design, and the same penalty per deletion.
    G$w <- G$mf[["(weights)"]] <- as.numeric(!held)
    m <- gam(G = G, sp = sp, method = "REML", control = ctrl)
    stopifnot(
      !length(m$warn),
      !isFALSE(m$converged),
      isTRUE(all.equal(unname(m$full.sp), sp)),
      all(m$prior.weights == G$w)
    )
    p <- predict_multinomial_long(m)
    grad <- crossprod(G$X, G$w * (G$y - s$total * p)) - S %*% coef(m)
    y <- G$y[held]
    half <- delta[held]
    q <- softmax(half)
    p0 <- softmax(ncv$linear.predictors[held])
    change <- half - ncv$linear.predictors[held]
    centred <- change - sum(change * p0)
    ll <- dmultinom(y, prob = p0, log = TRUE)
    gain <- sum(y * centred) - s$total * sum(p0 * centred^2) / 2
    data.frame(
      replicate = i,
      sp = sp,
      site = j,
      ya = y[1],
      yb = y[2],
      yc = y[3],
      pa = p[held][1],
      pb = p[held][2],
      pc = p[held][3],
      step_a = q[1],
      step_b = q[2],
      step_c = q[3],
      exact = -dmultinom(y, prob = p[held], log = TRUE),
      ncv = -dmultinom(y, prob = q, log = TRUE),
      qncv = -(ll + gain),
      gradient = max(abs(grad))
    )
  }
  z <- do.call(rbind, lapply(seq_len(s$n), refit))
  stopifnot(
    abs(sum(z$ncv) - as.numeric(ncv$NCV)) < 1e-7,
    abs(sum(z$qncv) - as.numeric(qncv$NCV)) < 1e-7
  )
  z
}
grid <- expand.grid(i = c(1, 3, 4), sp = c(10, 300, 1e6))
z <- do.call(rbind, Map(verify, grid$i, grid$sp))
print(aggregate(cbind(exact, ncv, qncv) ~ replicate + sp, z, sum), digits = 10)
cat(
  "Largest absolute component of retained penalised gradient",
  max(z$gradient),
  "\n"
)
cat(
  "Largest absolute probability difference",
  max(abs(z[, 7:9] - z[, 10:12])),
  "\n"
)
stopifnot(nrow(z) == 9 * s$n, max(z$gradient) < 1e-4)
write.csv(z, file.path(out, "verify.csv"), row.names = FALSE)
