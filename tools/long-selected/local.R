# Follow up failures of the outer optimiser. Compare the selected score
# with fixed-penalty refits on each side, one log multiplier at a time.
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
ids <- if (length(args) > 1) args[-1] else settings$id
stopifnot(dir.exists(out), all(ids %in% settings$id))
check <- function(d, method, batch) {
  fits <- lapply(batch$fits, "[[", method)
  flags <- fit_flags(d, method, fits)
  idx <- which(flags$usable & flags$convergence != "full convergence")
  # Also include the largest final gradient among the converged fits.
  control <- which.max(ifelse(
    flags$convergence == "full convergence",
    flags$gradient,
    NA
  ))
  G <- setup(d)
  one <- function(i) {
    f <- fits[[i]]
    G$y <- G$mf$y <- batch$y[[i]]
    fit <- function(delta) {
      m <- gam(
        G = G,
        method = method,
        nei = if (method != "REML") d$nei,
        sp = f$sp * exp(delta)
      )
      stopifnot(identical(m$method, method), length(m$sp) == 0)
      list(score = as.numeric(m$gcv.ubre), b = coef(m))
    }
    ref <- fit(0)
    # This is a local check. A boundary solution can have a very flat
    # criterion and the comparison cannot rule out other optima.
    h <- 0.1
    k <- length(f$sp)
    offsets <- rbind(diag(k), -diag(k)) * h
    change <- apply(offsets, 1, function(x) fit(x)$score - ref$score)
    data.frame(
      id = d$id,
      method,
      replicate = i,
      convergence = f$conv,
      gradient = f$grad,
      beta_error = max(abs(ref$b - f$b)),
      fixed_score = ref$score,
      best_change = min(change),
      max_change = max(change)
    )
  }
  do.call(rbind, lapply(c(idx, control), one))
}
results <- list()
for (id in ids) {
  d <- study_design(settings[settings$id == id, ])
  batch <- read_cell(out, d)
  for (method in methods3) {
    results[[length(results) + 1L]] <- check(d, method, batch)
  }
}
tab <- do.call(rbind, results)
write.csv(tab, file.path(out, "local.csv"), row.names = FALSE)
print(aggregate(
  cbind(beta_error, best_change, gradient) ~ method + convergence,
  tab,
  range
))
