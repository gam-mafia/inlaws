# At each penalty use the very same deleted-data fits and replace each
# held-out count by its expectation in the log score. Also check the
# numerical search against a grid with a quarter of the original spacing.
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "core.R"))
sim <- generate(subset(design, label == "extra_c"), reps)
basis <- make_design(sim)
grid <- c(-20, seq(-8, 20, by = 0.25), 22, 25)
target <- function(i) {
  d <- response(sim, i, basis)
  prof <- do.call(
    rbind,
    lapply(grid, function(x) evaluate(d, penalty(x), expected = TRUE))
  )
  pars <- c(
    search_NCV = best(d, prof, "ncv"),
    LOO = best(d, prof, "exact"),
    expected_LOO = best(d, prof, "expected"),
    oracle = best(d, prof, "loss")
  )
  mat <- do.call(
    rbind,
    lapply(pars, function(sp) {
      evaluate(d, sp, expected = TRUE, details = TRUE)$values
    })
  )
  data.frame(
    replicate = i,
    method = names(pars),
    sp = unname(pars),
    mat,
    row.names = NULL
  )
}
ans <- map(seq_len(reps), target)
failed <- which(vapply(ans, inherits, TRUE, "try-error"))
if (length(failed)) {
  stop(ans[[failed[1L]]])
}
z <- do.call(rbind, ans)
write.csv(z, file.path(out, "target.csv"), row.names = FALSE)
print(aggregate(
  cbind(
    linear = edf < 3.05,
    loss,
    mse,
    contrast_mse,
    coverage,
    width,
    expected
  ) ~ method,
  z,
  mean
))
v <- read.csv(file.path(out, "extra_c-values.csv"))
for (method in c("LOO", "search_NCV", "oracle")) {
  dense <- z[z$method == method, ]
  coarse <- v[v$method == method, ]
  score <- switch(method, LOO = "exact", search_NCV = "ncv", oracle = "loss")
  stopifnot(all(dense$replicate == coarse$replicate))
  cat(
    method,
    "changed near-linear decisions",
    sum((dense$edf < 3.05) != (coarse$edf < 3.05)),
    "maximum objective difference",
    max(abs(dense[[score]] - coarse[[score]])),
    "\n"
  )
}
