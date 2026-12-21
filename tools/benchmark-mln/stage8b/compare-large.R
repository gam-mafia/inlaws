# Rescore both fits with the same production product grid.
source("tools/benchmark-mln/stage8b/setup.R")
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% c(3L, 5L))
product <- readRDS(args[1L])
nested <- readRDS(args[2L])
ref <- product$fit
test <- nested$fit
out <- args[3L]
stopifnot(identical(ref$y, test$y),
          identical(ref$family$loading.map, test$family$loading.map),
          identical(ref$family$refcat, test$family$refcat),
          identical(names(coef(ref)), names(coef(test))),
          identical(names(ref$sp), names(test$sp)),
          identical(ref$family$nthreads, test$family$nthreads))
fine <- ref$family
fine$factor_nodes <- 11L
covariance <- function(fit) multinomial_logistic_normal_covariance(fit)[1L, , ]
V <- covariance(ref)
evaluate <- getFromNamespace(".mln_deriv", "inlaws")
compare <- function(run, name) {
  g <- run$fit
  eta <- as.matrix(g$linear.predictors)
  mass <- evaluate(g$y, eta, NULL, fine, 0L)$l0
  own <- g$family$ll(g$y, NULL, NULL, NULL, g$family, eta = eta)$l0
  stopifnot(abs(sum(own) - g$l) < 1e-7, all(is.finite(mass)))
  data.frame(rule = name, n = nrow(g$y), J = ncol(g$y), threads = g$family$nthreads,
    iterations = g$outer.info$iter, seconds = run$time[["elapsed"]],
    loglik = g$l, loglik11 = sum(mass), max_abs_logmass = max(abs(mass - own)),
    reml = unname(g$gcv.ubre), edf = sum(g$edf), sigma = exp(eta[1L, 30L]),
    max_abs_coef = max(abs(coef(g) - coef(ref))),
    max_abs_mean = max(abs(eta[, 1:29] - ref$linear.predictors[, 1:29])),
    max_relative_sp = max(abs(g$sp / ref$sp - 1)),
    relative_cov = norm(covariance(g) - V, "F") / norm(V, "F"))
}
tab <- rbind(compare(product, "product7"), compare(nested, "nested4"))
# Optional /usr/bin/time output from macOS (-l) or GNU time (-v).
peak_mib <- function(path) {
  lines <- readLines(path)
  mac <- grep("maximum resident set size$", lines, value = TRUE)
  if (length(mac) == 1L) return(as.numeric(sub(" .*", "", trimws(mac))) / 2^20)
  linux <- grep("Maximum resident set size [(]kbytes[)]", lines, value = TRUE)
  stopifnot(length(linux) == 1L)
  as.numeric(sub("^.*: *", "", linux)) / 1024
}
if (length(args) == 5L)
  tab$peak_mib <- vapply(args[4:5], peak_mib, 0, USE.NAMES = FALSE)
print(tab, digits = 9)
write.csv(tab, file.path(out, "large.csv"), row.names = FALSE)
