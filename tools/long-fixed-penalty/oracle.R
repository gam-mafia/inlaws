# Enumerate the Dirichlet-multinomial count vectors under the truth.
# Only marginal counts enter expected derivatives, but the joint law is
# essential for the covariance of a composition's score away from truth.
support <- function(d) {
  if (!d$dm) {
    return(NULL)
  }
  N <- d$N
  y <- do.call(
    rbind,
    lapply(0:N, function(a) {
      b <- 0:(N - a)
      cbind(a, b, N - a - b)
    })
  )
  lbb <- function(x, n, a, b) {
    lchoose(n, x) + lbeta(a + x, b + n - x) - lbeta(a, b)
  }
  joint <- apply(d$truth, 1, function(p) {
    a <- 12 * p
    exp(
      lbb(y[, 1], N, a[1], a[2] + a[3]) +
        lbb(y[, 2], N - y[, 1], a[2], a[3])
    )
  })
  stopifnot(max(abs(colSums(joint) - 1)) < 1e-10)
  marginal <- lapply(1:3, function(j) rowsum(joint, y[, j]))
  for (j in 1:3) {
    stopifnot(
      max(abs(drop(crossprod(0:N, marginal[[j]])) - N * d$truth[, j])) < 1e-9
    )
  }
  list(y = y, joint = joint, marginal = marginal)
}

population <- function(d, b, law, variance = TRUE) {
  p <- length(b)
  g <- numeric(p)
  H <- B <- matrix(0, p, p)
  R <- d$R
  phi <- exp(sum(R * b))
  k <- 0:d$N
  for (i in seq_len(d$n)) {
    X <- d$X[(i - 1) * 3 + 1:3, , drop = FALSE]
    q <- exp(drop(X %*% b))
    q <- q / sum(q)
    Z <- sweep(X, 2, drop(q %*% X))
    V <- crossprod(Z, q * Z)
    if (!d$dm) {
      prob <- d$truth[i, ]
      g <- g + d$N * drop(prob %*% Z)
      H <- H + d$N * V
      if (variance) {
        D <- sweep(X, 2, drop(prob %*% X))
        B <- B + d$N * crossprod(D, prob * D)
      }
      next
    }
    # Derivatives of log rising factorials on the log-shape scale.
    W <- sweep(Z, 2, R, "+")
    a <- phi * q
    u <- du <- numeric(3)
    if (variance) {
      U <- matrix(0, nrow(law$y), 3)
    }
    for (j in 1:3) {
      h <- a[j] * (digamma(k + a[j]) - digamma(a[j]))
      dh <- h + a[j]^2 * (trigamma(k + a[j]) - trigamma(a[j]))
      w <- law$marginal[[j]][, i]
      u[j] <- sum(w * h)
      du[j] <- sum(w * dh)
      if (variance) U[, j] <- h[law$y[, j] + 1L]
    }
    h0 <- phi * (digamma(d$N + phi) - digamma(phi))
    dh0 <- h0 + phi^2 * (trigamma(d$N + phi) - trigamma(phi))
    g <- g + drop(u %*% W) - h0 * R
    H <- H + sum(u) * V + dh0 * tcrossprod(R) - crossprod(W, du * W)
    if (variance) {
      # Centre within each design point. The total-count term is fixed.
      U <- sweep(U, 2, u)
      B <- B + crossprod(W, crossprod(U, law$joint[, i] * U) %*% W)
    }
  }
  list(g = g, H = H, B = B)
}

# Choose fixed levels before generating data from the reference design.
penalties <- function(d, I) {
  edf <- function(logsp) sum(diag(solve(I + exp(logsp) * d$S, I)))
  fixed <- function(r) {
    exp(
      uniroot(
        function(x) edf(x) - (nrow(I) - 4 + r),
        c(-20, 20),
        tol = 1e-11
      )$root
    )
  }
  c(zero = 0, light = fixed(3), strong = fixed(1))
}

oracle <- function(d, sp, law) {
  # gam(G=..., sp=0) represents a fixed zero on the log scale as -30.
  lambda <- if (sp == 0) exp(-30) else sp
  P <- lambda * d$S
  b <- d$beta
  for (iteration in 1:30) {
    z <- population(d, b, law, FALSE)
    step <- solve(z$H + P, z$g - P %*% b)
    b <- b + drop(step)
    if (max(abs(step)) < 1e-11) break
  }
  z <- population(d, b, law)
  A <- z$H + P
  Vp <- chol2inv(chol(A))
  stopifnot(max(abs(z$g - P %*% b)) < 1e-7)
  if (sp == 0 || d$shape == "linear") {
    stopifnot(max(abs(b - d$beta)) < 1e-9)
  }
  list(
    sp = sp,
    lambda = lambda,
    b = b,
    Vp = Vp,
    Ve = Vp %*% z$H %*% Vp,
    V = Vp %*% z$B %*% Vp,
    edf = sum(diag(Vp %*% z$H)),
    score = max(abs(z$g - P %*% b))
  )
}
