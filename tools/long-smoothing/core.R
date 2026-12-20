# From the Inlaws checkout run the scripts in the order given in README.md.
# Command line arguments are output directory, replicate count and workers.
source("tools/long-jackknife-study.R")

# Only c has a smooth. Condition on Yc first, then split the rest into b
# and a using the common proportion r. The c intercept absorbs log(1+exp(u))
# where u is log(b/a), so the penalty on the smooth is unchanged.
make_design <- function(sim) {
  d <- sim$data
  d$y <- sim$counts[, 1L]
  setup <- gam(
    y ~ taxon + s(x, by = v, bs = "cr", k = 6, pc = 0.5),
    data = d,
    family = multinomial_long(d$id, d$taxon),
    knots = list(x = seq(0, 1, length.out = 6L)),
    method = "NCV",
    fit = FALSE
  )
  X <- setup$X[d$taxon == "c", -1, drop = FALSE]
  n <- nrow(X)
  # Rotate to a diagonal penalty. This keeps both unpenalised directions
  # intact even when the smoothing parameter is extremely large.
  S <- matrix(0, ncol(X), ncol(X))
  S[-1, -1] <- setup$S[[1L]]
  R <- solve(chol(crossprod(X) / n))
  eig <- eigen(crossprod(R, S %*% R), symmetric = TRUE)
  Z <- X %*% R %*% eig$vectors
  s <- eig$values
  s[5:6] <- 0
  stopifnot(
    all(s[1:4] > 0),
    setup$rank == 4L,
    max(abs(eig$values[5:6])) < 1e-10
  )
  products <- vapply(
    seq_len(n),
    function(i) c(tcrossprod(Z[i, ])),
    numeric(ncol(Z)^2)
  )
  list(Z = Z, s = s, products = products)
}

response <- function(sim, i, basis) {
  y <- matrix(sim$counts[, i], ncol = 3, byrow = TRUE)
  rest <- y[, 1] + y[, 2]
  N <- rowSums(y)
  r <- sum(y[, 2]) / sum(rest)
  rcv <- (sum(y[, 2]) - y[, 2]) / (sum(rest) - rest)
  stopifnot(all(rcv > 0 & rcv < 1))
  c(
    basis,
    list(
      n = nrow(y),
      N = N,
      y = y[, 3],
      b = y[, 2],
      r = r,
      rest = rest,
      rcv = rcv,
      truth = sim$truth
    )
  )
}

# Newton solves for all retained data sets at once, starting from the
# one-step deletion estimates. Every column omits a different complete group.
refit <- function(d, penalty, start) {
  Z <- d$Z
  k <- ncol(Z)
  B <- start
  active <- seq_len(d$n)
  pred <- score <- numeric(d$n)
  count <- 0L
  for (iter in 1:25) {
    idx <- cbind(active, seq_along(active))
    b <- B[, active, drop = FALSE]
    p <- plogis(Z %*% b)
    grad <- d$y - d$N * p
    grad[idx] <- 0
    g <- crossprod(Z, grad) - penalty * b
    keep <- colSums(abs(g)) > 1e-8
    score[active] <- colSums(abs(g))
    pred[active] <- p[idx]
    if (!any(keep)) {
      return(list(p = pred, score = max(score), solves = count))
    }
    w <- d$N * p * (1 - p)
    w[idx] <- 0
    active <- active[keep]
    g <- g[, keep, drop = FALSE]
    info <- d$products %*% w[, keep, drop = FALSE] + c(diag(penalty))
    # Every Hessian has only six columns, irrespective of the number of sites.
    db <- vapply(
      seq_along(active),
      function(j) {
        solve(matrix(info[, j], k, k), g[, j], tol = 0)
      },
      numeric(k)
    )
    change <- apply(abs(Z %*% db), 2L, max)
    if (any(change > 3)) {
      db <- sweep(db, 2L, pmax(1, change / 3), "/")
    }
    B[, active] <- B[, active, drop = FALSE] + db
    count <- count + length(active)
  }
  stop("Retained score failed to converge")
}

# q is the probability of c. The original logit predictors are u and
# logit(q)+log(1+exp(u)). Use their tangent at the fit for the one-step
# update, so the approximation agrees with the package parameterisation.
evaluate <- function(d, sp, exact = TRUE, details = FALSE, expected = FALSE) {
  Z <- d$Z
  S <- sp * d$s
  beta <- numeric(ncol(Z))
  for (it in 1:30) {
    eta <- drop(Z %*% beta)
    q <- plogis(eta)
    w <- d$N * q * (1 - q)
    g <- d$y - d$N * q
    grad <- drop(crossprod(Z, g)) - S * beta
    P <- chol2inv(chol(crossprod(Z, w * Z) + diag(S)))
    if (sum(abs(grad)) < 1e-8) {
      break
    }
    delta <- drop(P %*% grad)
    beta <- beta + delta / max(1, max(abs(Z %*% delta)) / 3)
  }
  stopifnot(sum(abs(grad)) < 1e-8)
  r <- d$r
  p <- cbind((1 - q) * (1 - r), (1 - q) * r, q)
  loss <- mean(d$N * rowSums(d$truth * log(d$truth / p)))
  error <- p - d$truth
  e <- error[, 3] - error[, 1]
  L <- Z %*% P
  h <- rowSums(L * Z)
  dz <- -g / (1 - w * h)
  du_score <- d$b - d$rest * r
  wu <- d$N * (1 - q) * r * (1 - r)
  du <- -du_score / (sum(wu) - wu)
  dt <- h * dz
  ru <- plogis(qlogis(r) + du)
  qu <- plogis(eta + dt + r * du + log1p(-ru) - log1p(-r))
  nll <- function(x, u) {
    -dbinom(d$y, d$N, x, log = TRUE) -
      dbinom(d$b, d$rest, u, log = TRUE)
  }
  ncv <- nll(qu, ru)
  qncv <- nll(q, r) - g * dt - du_score * du + (w * dt^2 + wu * du^2) / 2
  edf <- 1 + sum(w * h)
  values <- c(
    ncv = sum(ncv),
    qncv = sum(qncv),
    loss = loss,
    mse = mean(error^2),
    contrast_mse = mean(e^2),
    edf = edf
  )
  if (exact) {
    loo <- refit(d, S, beta + t(dz * L))
    cv <- nll(loo$p, d$rcv)
    values <- c(values, exact = sum(cv), max_score = loo$score)
    if (expected) {
      # Keep each retained fit but average the test score over a fresh count.
      held <- cbind((1 - loo$p) * (1 - d$rcv), (1 - loo$p) * d$rcv, loo$p)
      risk <- mean(d$N * rowSums(d$truth * log(d$truth / held)))
      values <- c(values, expected = risk)
    }
  }
  if (!details) {
    return(values)
  }

  # A like-for-like comparison of SEs using the same conditional
  # probability-scale jackknife at each selected smoothing parameter.
  # The first coefficient in this local basis controls the b:a split.
  J <- crossprod(cbind(du, dz * L)) * ((d$n - 1) / d$n)
  V <- matrix(0, ncol(J), ncol(J))
  V[1, 1] <- 1 / sum(wu)
  V[-1, -1] <- P
  B <- 0 * V
  B[-1, -1] <- P %*% (S * P)
  E <- V - B
  dq <- q * (1 - q) * Z
  dr <- (1 - q) * r * (1 - r)
  A <- cbind(-dr, -(1 - r) * dq)
  C <- cbind(0, dq)
  D <- rbind(A, cbind(dr, -r * dq), C)
  alpha <- sum((D %*% J) * D) / sum((D %*% E) * D)
  adj <- J + alpha * B
  half <- qnorm(.975) * sqrt(rowSums(((C - A) %*% adj) * (C - A)))
  values <- c(
    values,
    coverage = mean(abs(e) <= half),
    width = 2 * mean(half),
    multiplier = alpha
  )
  fit <- list(
    values = values,
    p = p,
    e = e,
    half = half,
    approx_p = cbind((1 - qu) * (1 - ru), (1 - qu) * ru, qu),
    ncv = ncv,
    qncv = qncv
  )
  if (exact) {
    fit$exact_p <- cbind((1 - loo$p) * (1 - d$rcv), (1 - loo$p) * d$rcv, loo$p)
    fit$exact <- cv
  }
  fit
}

grid <- c(-20, seq(-7, 16, by = 1), 19, 22, 25)
# At the two endpoints use a zero penalty and an effectively linear fit.
penalty <- function(x) if (x == min(grid)) 0 else exp(x)
map <- function(id, fun) {
  parallel::mclapply(
    id,
    fun,
    mc.cores = workers,
    mc.set.seed = FALSE,
    mc.preschedule = TRUE
  )
}

# Scan for all sampled local minima, optimise in the bracketing intervals
# and compare with the boundaries. All four objectives see the same grid.
best <- function(d, profile, name) {
  scores <- profile[, name]
  i <- which.min(scores)
  value <- scores[i]
  sp <- penalty(grid[i])
  candidates <- which(diff(sign(diff(scores))) > 0) + 1L
  for (j in candidates) {
    opt <- optimize(
      function(x) {
        evaluate(
          d,
          exp(x),
          exact = name %in% c("exact", "expected"),
          expected = name == "expected"
        )[name]
      },
      grid[c(j - 1L, j + 1L)],
      tol = 1e-4
    )
    if (opt$objective < value) {
      sp <- exp(opt$minimum)
      value <- opt$objective
    }
  }
  sp
}
