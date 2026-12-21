# Compare each fixed-parameter evaluation with product 7 on the same fit.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
runs <- args[1L]
out <- args[2L]
peak <- function(path) {
  lines <- readLines(path)
  mac <- grep("maximum resident set size$", lines, value = TRUE)
  if (length(mac) == 1L) return(as.numeric(sub(" .*", "", trimws(mac))) / 2^20)
  linux <- grep("Maximum resident set size [(]kbytes[)]", lines, value = TRUE)
  stopifnot(length(linux) == 1L)
  as.numeric(sub("^.*: *", "", linux)) / 1024
}
compare <- function(method) {
  read <- function(rule) {
    key <- file.path(runs, paste(method, rule, sep = "-"))
    z <- readRDS(paste0(key, ".rds"))
    z$stats$peak_mib <- peak(paste0(key, ".log"))
    stopifnot(z$stats$method == method, z$stats$rule == rule,
              all(is.finite(unlist(z$value))))
    z
  }
  baseline <- read("product")
  row <- function(rule) {
    z <- if (rule == "product") baseline else read(rule)
    stopifnot(identical(names(z$value), names(baseline$value)))
    err <- function(name) {
      x <- unlist(z$value[[name]])
      y <- unlist(baseline$value[[name]])
      if (!length(y)) return(NA_real_)
      stopifnot(length(x) == length(y))
      max(abs(x - y))
    }
    tab <- z$stats
    tab$score <- if (method == "reml") NA_real_ else z$value$score
    for (name in names(baseline$value))
      tab[[paste0("max_", name)]] <- err(name)
    tab
  }
  do.call(rbind, lapply(c("product", "nested4", "nested5"), row))
}
reml <- compare("reml")
cv <- rbind(compare("ncv"), compare("qncv"))
print(reml[, c("rule", "elapsed", "peak_mib", "max_d1H")])
print(cv[, c("method", "rule", "elapsed", "peak_mib", "max_score", "max_gradient")])
write.csv(reml, file.path(out, "reml.csv"), row.names = FALSE)
write.csv(cv, file.path(out, "cv.csv"), row.names = FALSE)

# One complete packed derivative array at 70 categories. Compare the
# level-five sliced result with exactly the same rule evaluated whole.
wide <- function(mode) {
  key <- file.path(runs, paste0("wide-", mode))
  item <- readRDS(paste0(key, ".rds"))
  item$stats$peak_mib <- peak(paste0(key, ".log"))
  item
}
modes <- c("product", "nested4", "nested5", "whole5")
tab <- do.call(rbind, lapply(modes, function(name) wide(name)$stats))
a <- wide("nested5")$value
b <- wide("whole5")$value
stopifnot(identical(names(a), names(b)))
delta <- vapply(names(a), function(n) max(abs(a[[n]] - b[[n]])), 0)
stopifnot(all(is.finite(delta)), max(delta) < 1e-8)
print(tab)
print(delta)
write.csv(tab, file.path(out, "wide.csv"), row.names = FALSE)
write.csv(as.data.frame(t(delta)), file.path(out, "slicing.csv"), row.names = FALSE)
