# Follow-up descriptive comparison. Classify the smooth for each log
# ratio by its own estimated EDF. These are data-selected strata.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "design.R"))
source(file.path(here, "analyse.R"))
out <- commandArgs(TRUE)[1]
diagnose <- function(d) {
  batch <- read_cell(out, d)
  result <- list()
  for (method in methods3) {
    fits <- Filter(
      function(f) is.null(f$error),
      lapply(batch$fits, "[[", method)
    )
    for (j in seq_len(1 + d$two)) {
      X <- d$X[seq(4 - j, nrow(d$X), 3), , drop = FALSE]
      classify <- function(f) {
        err <- drop(X %*% (f$b - d$beta))
        coverage <- function(V) {
          if (is.null(V)) {
            return(NA_real_)
          }
          se <- sqrt(rowSums((X %*% V) * X))
          mean(abs(err) <= qnorm(.975) * se)
        }
        c(
          edf = f$smooth[[j]],
          mse = mean(err^2),
          conditional = coverage(f$P),
          adjusted = coverage(if (!is.null(f$W)) f$P + f$W)
        )
      }
      stats <- t(vapply(fits, classify, numeric(4)))
      linear <- stats[, "edf"] < 1.05
      for (level in unique(linear)) {
        a <- stats[linear == level, , drop = FALSE]
        result[[length(result) + 1L]] <- data.frame(
          id = d$id,
          method,
          target = c("log_ca", "log_ba")[j],
          near_linear = level,
          n = nrow(a),
          rmse = sqrt(mean(a[, "mse"])),
          conditional = mean(a[, "conditional"]),
          adjusted = mean(a[, "adjusted"], na.rm = TRUE)
        )
      }
    }
  }
  do.call(rbind, result)
}
s <- subset(settings, n == 61)
z <- do.call(
  rbind,
  lapply(seq_len(nrow(s)), function(j) diagnose(study_design(s[j, ])))
)
write.csv(z, file.path(out, "edf.csv"), row.names = FALSE)
print(subset(z, startsWith(id, "dm") & method != "QNCV"), digits = 4)
