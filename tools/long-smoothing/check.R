# Cross-check the accelerated profiles against complete Inlaws fits and
# the per-group probability-scale jackknife at the same fixed penalties.
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "core.R"))
sim <- generate(subset(design, label == "extra_c"), reps)
basis <- make_design(sim)
v <- read.csv(file.path(out, "verify.csv"))
check_refit <- function(a) {
  i <- a$replicate[1L]
  sp <- a$sp[1L]
  d <- sim$data
  d$y <- sim$counts[, i]
  stopifnot(all(matrix(d$y, ncol = 3, byrow = TRUE) == as.matrix(a[, 4:6])))
  z <- evaluate(response(sim, i, basis), sp, details = TRUE)
  model <- gam(
    y ~ taxon + s(x, by = v, bs = "cr", k = 6, pc = 0.5),
    data = d,
    family = multinomial_long(d$id, d$taxon),
    knots = list(x = seq(0, 1, length.out = 6L)),
    method = "NCV",
    sp = sp,
    nei = long_nei(
      d$id,
      d$taxon,
      jackknife = TRUE,
      jackknife_scale = "probability"
    )
  )
  X <- model.matrix(model)
  p <- predict_multinomial_long(model)
  Jacobian <- p * (X - rowsum(p * X, d$id)[d$id, ])
  C <- Jacobian[d$taxon == "c", ] - Jacobian[d$taxon == "a", ]
  half <- qnorm(.975) * sqrt(rowSums((C %*% vcov(model)) * C))
  delta <- sapply(c("exact", "ncv", "qncv"), function(k) {
    max(abs(a[[k]] - z[[k]]))
  })
  data.frame(
    replicate = i,
    sp = sp,
    exact_p = max(abs(z$exact_p - as.matrix(a[7:9]))),
    step_p = max(abs(z$approx_p - as.matrix(a[10:12]))),
    half = max(abs(half - z$half)),
    multiplier = abs(z$values[["multiplier"]] - attr(model$Ve, "inv.learn")),
    exact = delta[["exact"]],
    ncv = delta[["ncv"]],
    qncv = delta[["qncv"]]
  )
}
errors <- do.call(rbind, lapply(split(v, list(v$replicate, v$sp)), check_refit))
print(errors)
stopifnot(
  nrow(errors) == 9L,
  max(errors$exact_p) < 1e-6,
  max(errors$step_p) < 1e-6,
  max(errors$half) < 1e-6,
  max(errors$multiplier) < 1e-4,
  max(errors[6:8]) < 1e-5
)
write.csv(errors, file.path(out, "verification-errors.csv"), row.names = FALSE)
