# Pair the selected one-smooth fits with Stage 2 on the same counts.
# Rscript --vanilla tools/long-selected/benchmark.R SELECTED_DIR FIXED_DIR
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
source(file.path(here, "analyse.R"))
args <- commandArgs(TRUE)
out <- args[1]
fixed <- args[2]
stopifnot(dir.exists(out), dir.exists(fixed))
mcse <- function(x) sd(x) / sqrt(length(x))
benchmark <- function(d) {
  batch <- read_cell(out, d)
  X <- d$X[seq(3, nrow(d$X), 3), , drop = FALSE]
  record <- function(b, V) {
    err <- drop(X %*% (b - d$beta))
    se <- sqrt(rowSums((X %*% V) * X))
    c(
      rate = mean(abs(err) <= qnorm(.975) * se),
      width = 2 * qnorm(.975) * mean(se),
      mse = mean(err^2)
    )
  }
  selected <- lapply(methods3, function(m) {
    t(vapply(
      batch$fits,
      function(x) {
        f <- x[[m]]
        if (is.null(f$b)) {
          return(rep(NA_real_, 3))
        }
        record(f$b, f$P)
      },
      c(rate = 0, width = 0, mse = 0)
    ))
  })
  rows <- list()
  for (level in c("zero", "light", "strong")) {
    path <- file.path(
      fixed,
      paste0("fits_", d$model, "_curve_", d$n, "_", level, ".rds")
    )
    ref <- readRDS(path)
    n <- length(batch$fits)
    stopifnot(
      ref$seed == d$seed,
      ref$n == d$n,
      nrow(ref$b) >= n,
      ref$model == d$model,
      !any(nzchar(ref$flags$error[seq_len(n)]))
    )
    G <- setup(d)
    for (i in c(1, n)) {
      G$y <- G$mf$y <- batch$y[[i]]
      m <- gam(G = G, sp = ref$ref$sp, method = "REML")
      stopifnot(
        max(abs(coef(m) - ref$b[i, ])) < 1e-7,
        max(abs(m$Vp - ref$Vp[,, i])) < 1e-7
      )
    }
    fixed_results <- t(vapply(
      seq_len(n),
      function(i) record(ref$b[i, ], ref$Vp[,, i]),
      c(rate = 0, width = 0, mse = 0)
    ))
    for (k in seq_along(methods3)) {
      y <- selected[[k]]
      keep <- complete.cases(y)
      delta <- y[keep, , drop = FALSE] - fixed_results[keep, , drop = FALSE]
      rows[[length(rows) + 1L]] <- data.frame(
        id = d$id,
        method = methods3[k],
        level,
        n = sum(keep),
        fixed_coverage = mean(fixed_results[keep, "rate"]),
        selected_coverage = mean(y[keep, "rate"]),
        coverage_change = mean(delta[, "rate"]),
        coverage_mcse = mcse(delta[, "rate"]),
        width_change = mean(delta[, "width"]),
        width_mcse = mcse(delta[, "width"]),
        mse_change = mean(delta[, "mse"]),
        mse_mcse = mcse(delta[, "mse"])
      )
    }
  }
  do.call(rbind, rows)
}
s <- subset(settings, scenario != "two61")
res <- do.call(
  rbind,
  lapply(seq_len(nrow(s)), function(j) benchmark(study_design(s[j, ])))
)
write.csv(res, file.path(out, "benchmark.csv"), row.names = FALSE)
print(subset(res, level == "light"), digits = 4)
