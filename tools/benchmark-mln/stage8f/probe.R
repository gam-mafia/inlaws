# Same counts, log odds and factor loadings for both conditional models.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8f/inputs.R")
source("tools/benchmark-mln/stage8f/timers.R")
out <- commandArgs(trailingOnly = TRUE)
stopifnot(length(out) == 1L, capabilities("profmem"))
allocations <- function(expression) {
  path <- tempfile()
  on.exit(unlink(path))
  Rprofmem(path, threshold = 4096)
  result <- tryCatch(force(expression), finally = Rprofmem(NULL))
  bytes <- as.numeric(sub(" .*", "", grep("^[0-9]", readLines(path), value = TRUE)))
  list(value = result, mib = sum(bytes) / 2^20, largest = max(bytes) / 2^20)
}
probe <- function(J, r, mixed) {
  data <- inputs(J, r, mixed, 2L)
  y <- data$y
  eta <- data$eta
  f <- data$family
  # Use a separate, untimed call for the memory profile and as a
  # reference for all the measured derivatives of this order.
  reference <- lapply(0:2, function(d) allocations(ns$.mln_deriv(y, eta, NULL, f, d)))
  stopifnot(max(abs(reference[[1L]]$value$l0 - reference[[3L]]$value$l0)) < 1e-8,
            max(abs(reference[[2L]]$value$l1 - reference[[3L]]$value$l1)) < 1e-8)
  ans <- list()
  for (i in seq_len(3L)) for (order in (0:2 + i - 1L) %% 3L) {
    ref <- reference[[order + 1L]]
    gc()
    totals[] <<- 0
    before <- clock()
    z <- integrate_factors(y, eta, rep(1, nrow(y)), f, order)
    elapsed <- clock() - before
    stopifnot(identical(z, ref$value, num.eq = FALSE),
              (totals["moments"] > 0) == (order > 0L),
              (totals["quadrature"] > 0) == mixed,
              (totals["packed"] > 0) == (!mixed && order == 2L &&
                 is.null(ns$C_mln_factor_counts)))
    ans[[length(ans) + 1L]] <- data.frame(J, rank = r, mixed, p = ncol(eta),
        rows = nrow(y), order, rep = i, seconds = elapsed, as.list(totals),
        allocated_mib = ref$mib, largest_mib = ref$largest)
  }
  message(J, " categories, rank ", r, ", mixed = ", mixed)
  do.call(rbind, ans)
}
# Warm the wrappers and JIT compiler before the shortest measurements.
invisible(probe(30L, 4L, FALSE))
invisible(probe(30L, 4L, TRUE))
tab <- list()
for (r in 4:5) for (J in c(30L, 70L)) for (mixed in c(FALSE, TRUE)) {
  tab[[length(tab) + 1L]] <- probe(J, r, mixed)
  write.csv(do.call(rbind, tab), file.path(out, "probes.csv"), row.names = FALSE)
}
