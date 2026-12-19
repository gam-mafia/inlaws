# The two predictors share column 32. The overlapping deletions have
# ranks below, at and above p/4, with repeated predictions across groups.
set.seed(172)
p <- 64L
n <- 16L
X <- matrix(rnorm(n * p), n)
attr(X, "lpi") <- list(1:32, 32:64)
beta <- rnorm(p)
offset <- list(runif(n), runif(n))
H <- crossprod(X) + diag(2 * p, p)
llf <- list(l1 = matrix(rnorm(n * 2), n),
            l2 = cbind(-runif(n), rnorm(n), runif(n)))
deleted <- list(3L, 1:8, 6:14, 2:4)
predicted <- list(3L, c(8L, 3L), c(8L, 6L), 4L)
nei <- list(a = unlist(deleted), ma = cumsum(lengths(deleted)),
            d = unlist(predicted), md = cumsum(lengths(predicted)))

# Assemble independent dense systems, one observation at a time.
design <- function(i) rbind(c(X[i, 1:32], numeric(32)),
                           c(numeric(31), X[i, 32:64]))
delta <- matrix(0, length(deleted), p)
eta <- matrix(0, length(nei$d), 2)
group <- rep(seq_along(deleted), lengths(predicted))
for (j in seq_along(deleted)) {
  held <- H
  score <- numeric(p)
  for (i in deleted[[j]]) {
    D <- design(i)
    W <- matrix(llf$l2[i, c(1, 2, 2, 3)], 2)
    held <- held + crossprod(D, W %*% D)
    score <- score + drop(crossprod(D, llf$l1[i, ]))
  }
  delta[j, ] <- solve(held, score)
  for (i in which(group == j)) {
    k <- nei$d[i]
    eta[i, ] <- design(k) %*% (beta - delta[j, ]) + c(offset[[1]][k], offset[[2]][k])
  }
}

# A mismatched factor must fail the residual check and use the dense solve.
small <- getFromNamespace(".inlaws_small_deletion", "inlaws")
jj <- attr(X, "lpi")
expect_equal(small(X, deleted[[2]], llf, H, chol(H), jj), delta[2, ], tolerance = 1e-10)
expect_null(small(X, deleted[[2]], llf, H, chol(H) * 2, jj))
update <- getFromNamespace(".inlaws_gamlss_jackknife", "inlaws")
for (R in list(chol(H), NULL, chol(H) * 2)) {
  z <- update(X, nei, beta, llf, H, offset, R = R)$NCV
  expect_equal(attr(z, "deta.cv"), delta, tolerance = 1e-10)
  expect_equal(attr(z, "eta.cv"), eta, tolerance = 1e-10)
}
