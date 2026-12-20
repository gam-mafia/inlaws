# Rscript --vanilla tools/long-smoothing/profiles.R OUTPUT 400 3
# Place core.R beside this script. Run native.R first.
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "core.R"))
native <- read.csv(file.path(out, "native.csv"))

# Benchmark using a single population penalty per scenario. Select by
# expected new-count log loss on an independent ensemble of training sets.
oracle <- function(spec, basis) {
  spec$seed <- spec$seed + 100000L
  training <- generate(spec, reps)
  mult <- exp(seq(0, 10, by = 0.125))
  risk <- map(seq_len(reps), function(i) {
    d <- response(training, i, basis)
    vapply(mult, function(sp) evaluate(d, sp, exact = FALSE)["loss"], 0)
  })
  stopifnot(!any(vapply(risk, inherits, TRUE, "try-error")))
  risk <- do.call(cbind, risk)
  q <- which.min(rowMeans(risk))
  stopifnot(q > 1, q < length(mult))
  data.frame(
    label = spec$label,
    sp = mult,
    loss = rowMeans(risk),
    mcse = apply(risk, 1, sd) / sqrt(reps),
    chosen = seq_along(mult) == q
  )
}

compare <- function(i, sim, basis, fits, fixed) {
  d <- response(sim, i, basis)
  m <- fits[fits$replicate == i, ]
  v <- lapply(grid, function(x) evaluate(d, penalty(x)))
  profile <- do.call(rbind, v)
  pars <- c(
    setNames(m$sp, m$method),
    search_NCV = best(d, profile, "ncv"),
    search_QNCV = best(d, profile, "qncv"),
    LOO = best(d, profile, "exact"),
    fixed_oracle = fixed,
    oracle = best(d, profile, "loss")
  )
  # The oracle can use the true mean for the realised training data.
  # No oracle prediction enters a held-out score for another method.
  chosen <- lapply(pars, function(sp) evaluate(d, sp, details = TRUE))
  mat <- do.call(rbind, lapply(chosen, "[[", "values"))
  check <- max(abs(mat[m$method, "loss"] - m$loss))
  error <- max(abs(
    c(mat["NCV", "ncv"], mat["QNCV", "qncv"]) -
      m$criterion[match(c("NCV", "QNCV"), m$method)]
  ))
  metrics <- data.frame(
    label = m$label[1L],
    replicate = i,
    method = names(pars),
    sp = unname(pars),
    mat,
    loss_check = check,
    score_check = error,
    clean_native = all(m$clean),
    row.names = NULL
  )
  detail <- lapply(chosen, function(z) {
    cbind(
      error = z$e,
      mse = z$e^2,
      coverage = abs(z$e) <= z$half,
      width = 2 * z$half
    )
  })
  list(
    results = metrics,
    curve = data.frame(
      label = m$label[1L],
      replicate = i,
      sp = vapply(grid, penalty, 0),
      profile
    ),
    sites = do.call(rbind, detail)
  )
}

for (label in c("extra_c", "pilot", "extra_b")) {
  spec <- design[design$label == label, ]
  sim <- generate(spec, reps)
  basis <- make_design(sim)
  fits <- native[native$label == label & native$replicate <= reps, ]
  stopifnot(nrow(fits) == reps * 3L, all(is.finite(fits$sp)))
  start <- proc.time()[3L]
  fixed <- oracle(spec, basis)
  write.csv(
    fixed,
    file.path(out, paste0(label, "-risk.csv")),
    row.names = FALSE
  )
  cat(label, "fixed penalty", fixed$sp[fixed$chosen], "\n")
  ans <- map(seq_len(reps), function(i) {
    compare(i, sim, basis, fits, fixed$sp[fixed$chosen])
  })
  fail <- which(vapply(ans, inherits, TRUE, "try-error"))
  if (length(fail)) {
    stop(ans[[fail[1]]])
  }
  values <- do.call(rbind, lapply(ans, "[[", "results"))
  curves <- do.call(rbind, lapply(ans, "[[", "curve"))
  locations <- Reduce("+", lapply(ans, "[[", "sites")) / reps
  locations <- data.frame(
    label,
    method = rep(unique(values$method), each = spec$n),
    x = unique(sim$data$x),
    locations
  )
  write.csv(
    values,
    file.path(out, paste0(label, "-values.csv")),
    row.names = FALSE
  )
  write.csv(
    curves,
    file.path(out, paste0(label, "-curves.csv")),
    row.names = FALSE
  )
  write.csv(
    locations,
    file.path(out, paste0(label, "-locations.csv")),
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
  print(sapply(values[c("max_score", "loss_check", "score_check")], max))
  cat(label, "elapsed", proc.time()[3L] - start, "s\n")
  flush.console()
}
