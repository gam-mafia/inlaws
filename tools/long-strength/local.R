# Investigate incomplete outer convergence with fixed-penalty refits.
# Run on complete cell(s). Use the original package recurrence.
# Rscript --vanilla tools/long-strength/local.R RESULTS [cell IDs]
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
source("tools/long-strength/design.R")
args <- commandArgs(TRUE)
out <- args[1]
ids <- if (length(args) > 1L) args[-1L] else strengths$id
stopifnot(dir.exists(out), all(ids %in% strengths$id))

check <- function(d, method, batch) {
  fits <- lapply(batch$fits, function(p) p[[d$mode]][[method]])
  flags <- fit_flags(d, method, fits)
  idx <- which(flags$usable & flags$convergence != "full convergence")
  control <- which.max(ifelse(
    flags$convergence == "full convergence",
    flags$gradient,
    NA
  ))
  G <- setup(d)
  one <- function(i) {
    f <- fits[[i]]
    G$y <- G$mf$y <- batch$y[[i]]
    refit <- function(delta) {
      m <- gam(
        G = G,
        method = method,
        nei = if (method != "REML") d$nei,
        sp = f$sp * exp(delta)
      )
      stopifnot(identical(m$method, method), length(m$sp) == 0)
      list(score = as.numeric(m$gcv.ubre), b = coef(m))
    }
    ref <- refit(0)
    steps <- .1 * rbind(diag(2), -diag(2))
    changes <- apply(steps, 1, function(x) refit(x)$score - ref$score)
    data.frame(
      id = d$id,
      mode = d$mode,
      method,
      replicate = i,
      convergence = f$conv,
      gradient = f$grad,
      beta_error = max(abs(ref$b - f$b)),
      fixed_score = ref$score,
      best_change = min(changes),
      max_change = max(changes)
    )
  }
  do.call(rbind, lapply(c(idx, control), one))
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
write.csv(tab, file.path(out, "local.csv"), row.names = FALSE)
print(aggregate(cbind(best_change, beta_error) ~ convergence, tab, range))
