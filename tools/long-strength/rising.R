# Study only. Counts are at most 60 and all totals coincide. Evaluate
# repeated terms once and avoid ifelse in the small-count recurrence.
# The summation and arithmetic order match R/dirmult-rising.R. See verify.R.
small_counts <- function(la, m, order = 2L) {
  n <- length(m)
  if (max(m) > 64L || order > 3L || any(!is.finite(la))) {
    return(original(la, m, order))
  }
  repeated <- all(m == m[1L]) && all(la == la[1L])
  if (repeated) {
    la <- la[1L]
    m <- m[1L]
  }
  r <- D2 <- D3 <- dA <- numeric(length(m))
  A <- as.numeric(m > 0)
  B <- -A
  for (k in seq_len(max(0, max(m) - 1L))) {
    jj <- which(m > k)
    z <- log(k) - la[jj]
    v <- exp(-abs(z))
    r[jj] <- r[jj] + pmax.int(z, 0) + log1p(v)
    if (order >= 1L) {
      pos <- z > 0
      q <- s <- v
      q[!pos] <- 1
      s[pos] <- 1
      q <- q / (1 + v)
      s <- s / (1 + v)
      A[jj] <- A[jj] + q
      dA[jj] <- dA[jj] - s
    }
    if (order >= 2L) {
      curvature <- q * s
      B[jj] <- B[jj] - q^2
      D2[jj] <- D2[jj] + curvature
    }
    if (order >= 3L) D3[jj] <- D3[jj] + curvature * (s - q)
  }
  out <- list(r = r)
  if (order >= 1L) {
    out$A <- A
  }
  if (order >= 2L) {
    out$B <- B
    out$D2 <- D2
  }
  if (order >= 3L) {
    out$D3 <- D3
  }
  if (order >= 1L) {
    out$dA <- dA
  }
  if (repeated) lapply(out, rep.int, times = n) else out
}
original <- getFromNamespace(".dirmult_rising", "inlaws")
study_setup <- function(G) {
  env <- new.env(parent = asNamespace("inlaws"))
  env$.dirmult_rising <- small_counts
  for (key in c(".dirmult_deriv", ".dirmult_initial_phi", ".dml_cv_score")) {
    f <- get(key, envir = env)
    environment(f) <- env
    env[[key]] <- f
  }
  for (key in c("ll", "initial", "ncv")) {
    environment(G$family[[key]]) <- env
  }
  G
}
