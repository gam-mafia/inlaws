# Change the number of independent groups or the number of counts per group.
# Compare the two ways of quadrupling the total count at the same cost in counts.
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "core.R"))
settings <- rbind(
  scenario("twice_groups", 302721, n = 122L, noise = "c"),
  scenario("four_depth", 302722, total = 240L, noise = "c"),
  scenario("four_groups", 302723, n = 244L, noise = "c")
)
run_one <- function(i, sim, basis, s) {
  d <- response(sim, i, basis)
  prof <- do.call(rbind, lapply(grid, function(x) evaluate(d, penalty(x))))
  pars <- c(
    search_NCV = best(d, prof, "ncv"),
    LOO = best(d, prof, "exact"),
    oracle = best(d, prof, "loss")
  )
  metrics <- do.call(
    rbind,
    lapply(pars, function(sp) evaluate(d, sp, details = TRUE)$values)
  )
  data.frame(
    label = s$label,
    n = s$n,
    total = s$total,
    replicate = i,
    method = names(pars),
    sp = unname(pars),
    metrics,
    row.names = NULL
  )
}
for (j in seq_len(nrow(settings))) {
  s <- settings[j, ]
  start <- proc.time()[3L]
  sim <- generate(s, reps)
  basis <- make_design(sim)
  ans <- map(seq_len(reps), function(i) run_one(i, sim, basis, s))
  fail <- which(vapply(ans, inherits, TRUE, "try-error"))
  if (length(fail)) {
    stop(ans[[fail[1]]])
  }
  values <- do.call(rbind, ans)
  write.csv(
    values,
    file.path(out, paste0(s$label, "-sensitivity.csv")),
    row.names = FALSE
  )
  print(aggregate(
    cbind(
      linear = edf < 3.05,
      loss,
      mse,
      contrast_mse,
      coverage,
      width
    ) ~ method,
    values,
    mean
  ))
  cat(s$label, "elapsed", proc.time()[3L] - start, "s\n")
  flush.console()
}
