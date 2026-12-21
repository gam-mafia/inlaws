# Read the RDS files written by stage8f/fit.R. Report timings inside
# mgcv's ll calls separately from the work to initialise coefficients.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
profile <- function(case) {
  z <- readRDS(file.path(args[1L], paste0(case, ".rds")))
  s <- z$calls
  stopifnot(all(s$deriv == 1), all(is.finite(s$loglik)),
            sum(s$solve == 1L) == 1L, any(s$solve == 2L))
  total <- unname(z$time[["elapsed"]])
  main <- total - sum(z$post)
  full <- sum(s$seconds)
  data.frame(case, total, main, null = z$post[["null"]], accuracy = z$post[["accuracy"]],
             iterations = z$iterations, setup = sum(s$solve == 1L),
             first_solve = sum(s$solve == 2L), later_solves = sum(s$solve > 2L),
             calls = nrow(s), full, conditional = sum(s$conditional),
             quadrature = sum(s$quadrature), moments = sum(s$moments),
             outside_calls = main - full, sd = z$sd)
}
cases <- c("large4", "large5", "mixed4", "mixed5")
tab <- do.call(rbind, lapply(cases, profile))
print(tab, digits = 4)
write.csv(tab, args[2L], row.names = FALSE)
