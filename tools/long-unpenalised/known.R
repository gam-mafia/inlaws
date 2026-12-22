# Control experiment. Hold the true mean probabilities fixed while estimating
# one common log concentration. Constants in the per-sample mass cancel.
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
out <- commandArgs(TRUE)[1]
estimate <- function(y, p, N) {
  loglik <- function(theta) {
    phi <- exp(theta)
    a <- phi * p
    sum(lgamma(phi) - lgamma(phi + N)) + sum(lgamma(a + y) - lgamma(a))
  }
  theta <- optimize(loglik, c(-3, 9), maximum = TRUE, tol = 1e-7)$maximum
  phi <- exp(theta)
  a <- phi * p
  first <- sum(digamma(phi) - digamma(phi + N)) +
    sum(p * (digamma(a + y) - digamma(a)))
  second <- sum(trigamma(phi) - trigamma(phi + N)) +
    sum(p^2 * (trigamma(a + y) - trigamma(a)))
  info <- -phi * first - phi^2 * second
  stopifnot(theta > -2.999, theta < 8.999, info > 0)
  c(log_phi = theta, se = 1 / sqrt(info))
}
run <- function(path) {
  z <- readRDS(path)
  d <- design_data(z$setting)
  set.seed(z$setting$seed)
  ans <- replicate(nrow(z$beta), estimate(draw(d), d$p, d$N))
  k <- which(names(d$beta) == "log_phi")
  valid <- !nzchar(z$flags$error)
  delta <- ans[1, valid] - z$beta[valid, k]
  err <- ans[1, valid] - d$beta[k]
  hit <- abs(err) <= qnorm(.975) * ans[2, valid]
  joint <- abs(z$beta[valid, k] - d$beta[k]) <=
    qnorm(.975) * sqrt(z$V[k, k, valid])
  mcse <- function(x) sd(x) / sqrt(length(x))
  data.frame(
    id = d$id,
    n = sum(valid),
    bias_known = mean(err),
    mcse_known = mcse(err),
    bias_joint = mean(err - delta),
    bias_change = mean(delta),
    bias_change_mcse = mcse(delta),
    coverage_known = mean(hit),
    coverage_joint = mean(joint),
    coverage_change = mean(hit - joint),
    coverage_change_mcse = mcse(hit - joint)
  )
}
files <- list.files(
  out,
  pattern = "^fits_dm_(intercept|linear)_.*[.]rds$",
  full.names = TRUE
)
ans <- do.call(rbind, lapply(files, run))
write.csv(ans, file.path(out, "known-mean.csv"), row.names = FALSE)
print(ans, digits = 4)
