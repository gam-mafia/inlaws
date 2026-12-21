# Isolated marginal derivatives on two matched rows, using the installed package.
suppressPackageStartupMessages(library("inlaws"))
source("tools/benchmark-mln/stage8f/inputs.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, args[1L] %in% c("mixed", "zero"), capabilities("profmem"))
mixed <- args[1L] == "mixed"
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
deriv <- getFromNamespace(".mln_deriv", "inlaws")
measure <- function(J, r, d) {
  x <- inputs(J, r, mixed, 2L)
  evaluate <- function() deriv(x$y, x$eta, NULL, x$family, d)
  key <- paste(args[1L], J, r, d, sep = "-")
  mem <- tempfile()
  on.exit(unlink(mem))
  Rprofmem(mem, threshold = 4096)
  z <- tryCatch(evaluate(), finally = Rprofmem(NULL))
  bytes <- as.numeric(sub(" .*", "", grep("^[0-9]", readLines(mem), value = TRUE)))
  stopifnot(all(is.finite(unlist(z))))
  saveRDS(z, file.path(out, paste0(key, ".rds")), compress = FALSE)
  times <- replicate(3L, {
    gc()
    start <- as.numeric(Sys.time())
    check <- evaluate()
    elapsed <- as.numeric(Sys.time()) - start
    stopifnot(identical(check, z, num.eq = FALSE))
    elapsed
  })
  message(key, "  ", round(median(times), 4))
  data.frame(key, J, rank = r, order = d, seconds = median(times),
             minimum = min(times), maximum = max(times), allocated_mib = sum(bytes)/2^20)
}
invisible(measure(30L, 4L, 2L))
tab <- list()
for (r in 4:5) for (J in c(30L, 70L)) for (d in 0:2) {
  tab[[length(tab) + 1L]] <- measure(J, r, d)
  write.csv(do.call(rbind, tab), file.path(out, "timings.csv"), row.names = FALSE)
}
