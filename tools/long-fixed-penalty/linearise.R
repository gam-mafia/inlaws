# Follow up covariance discrepancies with a paired comparison. The
# linearised estimator has exactly the reference covariance. Reusing the
# fitted counts for its score removes much of the Monte Carlo variation.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
out <- commandArgs(TRUE)[1]
paths <- list.files(out, pattern = "^fits_.*[.]rds$", full.names = TRUE)
stopifnot(length(paths) == 14L)

linearise <- function(path) {
  z <- readRDS(path)
  d <- design(z$model, z$n, z$shape)
  set.seed(z$seed)
  y <- replicate(nrow(z$b), draw(d))
  ok <- which(!nzchar(z$flags$error))
  y <- y[, ok, drop = FALSE]
  b <- z$b[ok, , drop = FALSE]
  ref <- z$ref
  # The penalty gradient and all fixed-total contributions are constant
  # across draws, hence cancel when centring the scores below.
  W <- d$X
  if (d$dm) {
    eta <- matrix(exp(drop(W %*% ref$b)), ncol = 3, byrow = TRUE)
    prob <- eta / rowSums(eta)
    p <- c(t(prob))
    id <- rep(seq_len(d$n), each = 3)
    W <- sweep(W - rowsum(p * W, id)[id, , drop = FALSE], 2, d$R, "+")
    a <- p * exp(sum(d$R * ref$b))
    y <- a * (digamma(y + a) - digamma(a))
  }
  score <- crossprod(W, y)
  linear <- t(ref$Vp %*% (score - rowMeans(score)))
  delta <- sweep(b, 2, colMeans(b))
  ij <- which(upper.tri(ref$V, diag = TRUE), arr.ind = TRUE)
  cross <- function(x) x[, ij[, 1]] * x[, ij[, 2]] * nrow(x) / (nrow(x) - 1)
  observed <- cross(delta)
  first <- cross(linear)
  difference <- observed - first
  nm <- c("b", "c", paste0("smooth", 1:5), if (d$dm) "log_phi")
  # Average the pointwise variance of log(p_c / p_a) over the grid.
  L <- d$X[seq(3, nrow(d$X), 3), , drop = FALSE]
  scale <- (crossprod(L) / d$n)[ij] * (1 + (ij[, 1] != ij[, 2]))
  project <- function(m) cbind(m, drop(m %*% scale))
  data.frame(
    id = z$id,
    term1 = c(nm[ij[, 1]], "log_ca"),
    term2 = c(nm[ij[, 2]], "log_ca"),
    oracle = c(ref$V[ij], sum(ref$V[ij] * scale)),
    linear = colMeans(project(first)),
    empirical = colMeans(project(observed)),
    paired = colMeans(project(difference)),
    paired_mcse = apply(project(difference), 2, sd) / sqrt(nrow(b))
  )
}
results <- do.call(rbind, lapply(paths, linearise))
write.csv(results, file.path(out, "paired.csv"), row.names = FALSE)
print(subset(results, term1 == "smooth1" & term2 == "log_phi"), digits = 4)
