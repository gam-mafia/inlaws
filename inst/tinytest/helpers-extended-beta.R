# Generate the two endpoint masses by stretching an ordinary beta response
# beyond the unit interval and clipping the result at zero and one.

parameters <- function(eta) {
  cbind(plogis(eta[, 1L]), exp(eta[, 2:3, drop = FALSE]))
}
reference_ll <- function(y, pars) {
  a <- pars[, 1L] * pars[, 2L]
  b <- (1 - pars[, 1L]) * pars[, 2L]
  kappa <- pars[, 3L]
  width <- 1 + 2 * kappa
  cut <- kappa / width
  inside <- y > 0 & y < 1
  out <- numeric(length(y))
  out[y == 0] <- pbeta(cut[y == 0], a[y == 0], b[y == 0], log.p = TRUE)
  out[y == 1] <- pbeta(cut[y == 1], b[y == 1], a[y == 1], log.p = TRUE)
  out[inside] <- dbeta(
    (y[inside] + kappa[inside]) / width[inside],
    a[inside],
    b[inside],
    log = TRUE
  ) -
    log(width[inside])
  out
}

draw <- function(eta) {
  p <- parameters(eta)
  x <- rbeta(nrow(eta), p[, 1] * p[, 2], (1 - p[, 1]) * p[, 2])
  pmin(1, pmax(0, (1 + 2 * p[, 3]) * x - p[, 3]))
}

f <- extended_beta()
