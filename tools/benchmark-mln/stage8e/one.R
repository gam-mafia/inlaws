# Use a private copy of the null code to count top-level likelihood calls.
# Do not count the conditional evaluations used to place the nodes.
suppressPackageStartupMessages(library("inlaws"))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
source(file.path(args[1L], "fixture.R"))
z <- fixture(args[2L])
ns <- asNamespace("inlaws")
env <- new.env(parent = ns)
for (name in grep("^\\.mln_null", ls(ns, all.names = TRUE), value = TRUE)) {
  fn <- get(name, ns)
  environment(fn) <- env
  env[[name]] <- fn
}
log_calls <- list()
full <- get(".mln_deriv", ns)
count <- get(".mln_factor_count", ns)
env$.mln_deriv <- function(y, eta, wt, family, order, ...) {
  nodes <- count(family)
  start <- proc.time()[["elapsed"]]
  a <- full(y, eta, wt, family, order, ...)
  gradient <- if (order && is.finite(a$l)) max(abs(colSums(a$l1))) else NA_real_
  log_calls[[length(log_calls) + 1L]] <<- data.frame(nodes, inner = family$nodes,
     order, loss = -a$l, gradient, time = proc.time()[["elapsed"]] - start)
  a
}
elapsed <- system.time(value <- do.call(env$.mln_null, z))[["elapsed"]]
calls <- do.call(rbind, log_calls)
out <- data.frame(case = args[2L], rank = z$family$rank, p = z$family$nlp,
    seconds = elapsed, deviance = value, evaluations = nrow(calls),
    full = sum(calls$nodes == count(z$family) & calls$inner == z$family$nodes),
    hessians = sum(calls$order == 2L), gradient = tail(calls$gradient, 1))
print(out)
saveRDS(list(result = out, calls = calls), paste0(args[3L], ".rds"))
stopifnot(is.finite(value))
