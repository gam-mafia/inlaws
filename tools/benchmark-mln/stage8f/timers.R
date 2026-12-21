# Scoped wall timers for the EFS path (value or score plus Hessian).
# Source into a fresh Rscript session for each study.
ns <- asNamespace("inlaws")
local_copy <- function(name, ...) {
  fun <- get(name, envir = ns)
  environment(fun) <- list2env(list(...), parent = ns)
  fun
}
clock <- function() as.numeric(Sys.time())
totals <- c(grid = 0, points = 0, shift = 0, conditional = 0, quadrature = 0,
            probability = 0, lgamma = 0, packed = 0, moments = 0, project = 0)
wrap <- function(key, fun) {
  force(key)
  force(fun)
  function(...) {
    t <- clock()
    ans <- fun(...)
    totals[[key]] <<- totals[[key]] + (clock() - t)
    ans
  }
}
# Separate placement from integration. Only the calls from factor_batch
# have the additional clocks for individual conditional kernels.
count_model <- local_copy(".multinomial_deriv",
    .multinomial_prob = wrap("probability", ns$.multinomial_prob),
    lgamma = wrap("lgamma", base::lgamma),
    .Call = wrap("packed", base::.Call))
conditional <- local_copy(".mln_deriv",
    .multinomial_deriv = count_model,
    .mln_block = local_copy(".mln_block", .Call = wrap("quadrature", base::.Call)))
# Stage 8h can compute conditional multinomial derivatives inside the
# factor batch. Keep those calls out of the posterior moment clock.
moments_call <- wrap("moments", base::.Call)
counts_call <- wrap("conditional", base::.Call)
batch_call <- function(entry, ...) {
  if (identical(entry, ns$C_mln_factor_counts))
    counts_call(entry, ...)
  else
    moments_call(entry, ...)
}
batch <- local_copy(".mln_factor_batch",
    .mln_factor_shift = wrap("shift", ns$.mln_factor_shift),
    .mln_deriv = wrap("conditional", conditional),
    .Call = batch_call)
integrate_factors <- local_copy(".mln_factor_deriv",
    .mln_product_grid = wrap("grid", ns$.mln_product_grid),
    .mln_product_points = wrap("points", ns$.mln_product_points),
    .mln_factor_batch = batch)
ll <- local_copy(".mln_ll",
    .mln_deriv = local_copy(".mln_deriv", .mln_factor_deriv = integrate_factors),
    .mln_gh = wrap("project", ns$.mln_gh))
