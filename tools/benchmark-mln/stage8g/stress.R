# Run separately with the stage 8f and current installations.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 1:2)
ns <- asNamespace("inlaws")
cases <- list(
  ordinary = expand.grid(base = c(-5, -2, 0, 2, 4, 6), y = c(0, 1, 10, 35, 100, 300),
                         sd = c(0, 1e-8, .03, .15, .55, 1, 2)),
  extreme = expand.grid(base = c(-800, -70, -5, -2, 0, 2, 5, 10, 14, 30, 50),
                        y = c(0, 1, 10, 20, 200, 1000, 1e4, 5e4, 1e5),
                        sd = c(0, 1e-8, 1e-6, 1e-4, .001, .005, .3, 1, 7, 30, 100)),
  large = expand.grid(base = c(-1, 4, 10, 12, 16), y = c(0, 1e5, 100001, 150002, 1e6),
                      sd = c(0, 1e-4, .03, .3, 1, 7)))
fits <- list()
for (n in c(7L, 15L, 60L)) {
  rule <- ns$.mln_rule(n)
  for (k in names(cases)) {
    x <- cases[[k]]
    z <- ns$.mln_inner(x$base, x$y, x$sd, rule, 3L, TRUE)
    stopifnot(all(is.finite(unlist(z))))
    for (order in 0:3) for (estimate in c(FALSE, TRUE)) {
      test <- ns$.mln_inner(x$base, x$y, x$sd, rule, order, estimate)
      stopifnot(identical(test, z[names(test)]))
    }
    fits[[paste0(k, n)]] <- do.call(cbind, z)
  }
}
if (length(args) == 1L) {
  saveRDS(fits, args[1L])
} else {
  ref <- readRDS(args[1L])
  stopifnot(identical(names(fits), names(ref)))
  results <- do.call(rbind, Map(function(x, y) {
    d <- abs(x - y) / (1 + abs(y))
    apply(d, 2L, max)
  }, fits, ref))
  print(signif(results, 4L))
  write.csv(data.frame(case = names(fits), results), args[2L], row.names = FALSE)
  stopifnot(max(results) < 1e-8)
}
