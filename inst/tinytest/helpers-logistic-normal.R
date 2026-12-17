# The second component is the denominator of both log ratios. Generate
# correlated Gaussian errors before mapping the data to the simplex.
inverse_alr <- function(z, reference = 1L) {
  components <- seq_len(ncol(z) + 1L)
  logs <- matrix(0, nrow(z), length(components))
  logs[, components[-reference]] <- z
  values <- exp(logs - apply(logs, 1L, max))
  values / rowSums(values)
}

alr <- function(y, reference = 1L) {
  log(y[, -reference, drop = FALSE] / y[, reference])
}

set.seed(315)
n <- 180L
dat <- data.frame(
  x = runif(n),
  o1 = rnorm(n, sd = 0.08),
  o2 = rnorm(n, sd = 0.08),
  os = rnorm(n, sd = 0.04)
)
mu <- with(dat, cbind(sin(2 * pi * x) + o1, -0.6 * cos(2 * pi * x) + o2))
sds <- with(dat, cbind(exp(-0.9 + 0.3 * x + os), 0.5))
errors <- cbind(rnorm(n), rnorm(n)) %*% chol(matrix(c(1, 0.45, 0.45, 1), 2L))
dat$y <- inverse_alr(mu + errors * sds, 2L)
colnames(dat$y) <- c("a", "b", "c")

# Smooth each log ratio separately. The first log-SD varies linearly,
# and the second log-SD and residual correlation are constant.
form <- list(
  y ~ s(x, k = 6) + offset(o1),
  ~ s(x, k = 6) + offset(o2),
  ~ x + offset(os),
  ~1,
  ~1
)

# The neighbourhoods delete whole compositions, including reordered and
# repeated held-out rows. Validate criterion derivatives with offsets and gamma.
nei <- list(
  a = c(4, 5, 6, 20, 21, 22, 4, 5, 6, 39, 40, 41),
  ma = c(3, 6, 9, 12),
  d = c(6, 22, 21, 5, 40),
  md = c(1, 3, 4, 5),
  jackknife = FALSE
)
