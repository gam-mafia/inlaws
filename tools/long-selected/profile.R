# Follow up near-linear estimates in the 61-group Dirichlet-multinomial.
# Hold the other penalty fixed where applicable. A finite comparison
# of criterion values cannot establish global optimality.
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
workers <- if (length(args) > 1) as.integer(args[2]) else 1L
if (.Platform$OS.type == "windows") {
  workers <- 1L
}
probe <- function(d) {
  batch <- read_cell(out, d)
  G <- setup(d)
  check <- function(i) {
    G$y <- G$mf$y <- batch$y[[i]]
    results <- list()
    for (method in methods3) {
      f <- batch$fits[[i]][[method]]
      if (is.null(f$b) || all(f$smooth >= 1.05)) {
        next
      }
      fit <- function(sp) {
        gam(G = G, method = method, nei = if (method != "REML") d$nei, sp = sp)
      }
      ref <- fit(f$sp)
      for (j in which(f$smooth < 1.05)) {
        grid <- 10^(-1:4)
        scores <- vapply(
          grid,
          function(s) {
            sp <- f$sp
            sp[j] <- s
            unname(fit(sp)$gcv.ubre)
          },
          0
        )
        results[[length(results) + 1L]] <- data.frame(
          id = d$id,
          method,
          replicate = i,
          target = c("log_ca", "log_ba")[j],
          edf = f$smooth[j],
          selected = f$sp[j],
          sp = grid,
          score_change = scores - as.numeric(ref$gcv.ubre),
          refit_error = max(abs(coef(ref) - f$b))
        )
      }
    }
    do.call(rbind, results)
  }
  z <- parallel::mclapply(
    seq_along(batch$fits),
    check,
    mc.cores = workers,
    mc.set.seed = FALSE
  )
  stopifnot(!any(vapply(z, inherits, TRUE, "try-error")))
  do.call(rbind, z)
}
s <- subset(settings, n == 61 & model == "dm")
tab <- do.call(
  rbind,
  lapply(seq_len(nrow(s)), function(j) probe(study_design(s[j, ])))
)
if (!is.null(tab) && nrow(tab) > 0) {
  write.csv(tab, file.path(out, "profile.csv"), row.names = FALSE)
  print(aggregate(score_change ~ id + method + target, tab, min))
}
