# Follow-up diagnostic for log(b/a) at x = 0.5. Compute directly from
# the taxon intercept, then compare against the full prediction design.
# Rscript --vanilla tools/long-strength/midpoint.R RESULTS [cell IDs]
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
source("tools/long-strength/design.R")
args <- commandArgs(TRUE)
out <- args[1]
ids <- if (length(args) > 1) args[-1L] else strengths$id
p <- read.csv(file.path(out, "points.csv"))
p <- subset(p, target == "log_ba" & type == "model_sp" & x == .5)
check <- function(d, method, batch) {
  j <- match("taxonb", d$G$term.names)
  k <- (which(d$x == .5) - 1) * 3 + 2
  stopifnot(max(abs(d$X[k, ] - as.numeric(seq_len(ncol(d$X)) == j))) < 1e-10)
  truth <- log(d$truth[d$x == .5, 2] / d$truth[d$x == .5, 1])
  take <- function(pair) {
    f <- pair[[d$mode]][[method]]
    if (is.null(f$b) || is.null(f$W)) {
      return(c(NA_real_, NA_real_))
    }
    c(f$b[j] - truth, sqrt(f$P[j, j] + f$W[j, j]))
  }
  z <- vapply(batch$fits, take, numeric(2))
  z <- z[, colSums(!is.finite(z)) == 0, drop = FALSE]
  n <- ncol(z)
  err <- z[1, ]
  half <- qnorm(.975) * z[2, ]
  rate <- mean(abs(err) <= half)
  ref <- p[p$id == d$id & p$mode == d$mode & p$method == method, ]
  stopifnot(
    nrow(ref) == 1L,
    abs(ref$coverage - rate) < 1e-12,
    abs(ref$bias - mean(err)) < 1e-9,
    abs(ref$width - 2 * mean(half)) < 1e-9
  )
  # Estimate average displacement from the other replicates only.
  shift <- (sum(err) - err) / (n - 1)
  data.frame(
    amplitude = d$amplitude,
    mode = d$mode,
    method,
    n,
    truth,
    bias = mean(err),
    bias_mcse = sd(err) / sqrt(n),
    empirical_sd = sd(err),
    rms_se = sqrt(mean(z[2, ]^2)),
    coverage = rate,
    miss_above = mean(err > half),
    miss_below = mean(err < -half),
    centred = mean(abs(err - shift) <= half)
  )
}
items <- list()
for (id in ids) {
  for (mode in modes) {
    d <- make_design(strengths[strengths$id == id, ], mode)
    if (mode == "known") {
      batch <- read_cell(out, d)
    }
    for (method in methods3) {
      items[[length(items) + 1L]] <- check(d, method, batch)
    }
  }
}
tab <- do.call(rbind, items)
write.csv(tab, file.path(out, "midpoint.csv"), row.names = FALSE)
print(subset(tab, method == "NCV"), digits = 4)
