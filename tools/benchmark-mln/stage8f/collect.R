# Summarise complete profiles, separating setup, Newton solves and postprocessing.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
runs <- args[1L]
out <- args[2L]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
dispersion <- read.csv("tools/benchmark-mln/stage8d/results/dispersion.csv")
large <- read.csv("tools/benchmark-mln/stage8d/results/large.csv")
read_result <- function(name) readRDS(file.path(runs, paste0(name, ".rds")))
summary_case <- function(label) {
  x <- read_result(label)
  stopifnot(x$case == label)
  r <- x$rank
  if (startsWith(label, "large")) {
    ref <- read_result(paste0("large-", r))$fit
    ref <- list(par = ref$coefficients, sp = ref$sp, deviance = ref$deviance)
    expected <- large[large$rank == r, ]
    stopifnot(length(x$sp) == expected$smooths, length(x$par) == expected$coefficients)
  } else {
    ref <- read_result(paste0("control", r))
    expected <- dispersion[dispersion$rank == r, ]
    stopifnot(abs(x$sd - expected$estimate) < 1e-9, abs(x$sp - expected$sp) < 1e-9)
  }
  stopifnot(nrow(expected) == 1L, expected$iterations == x$iterations,
            length(ref$par) == length(x$par), length(ref$sp) == length(x$sp))
  err <- c(max_coef_diff = max(abs(ref$par - x$par)), max_sp_diff = max(abs(ref$sp - x$sp)),
           deviance_diff = abs(ref$deviance - x$deviance))
  stopifnot(err[1L] < 1e-9, err[2L] < 1e-9, err[3L] < 1e-7)
  log <- readLines(file.path(runs, paste0(label, ".log")))
  trace <- grep("^iter = ", log, value = TRUE)
  it <- as.integer(sub("^iter = ([0-9]+).*", "\\1", trace))
  a <- x$calls
  # The first callback comes from initial.spg. Each later iteration
  # zero opens a new coefficient solve in gam.fit5 (mgcv 1.9-5).
  a$solve <- a$solve - 1L
  stopifnot(nrow(a) == length(x$predictors), sum(a$solve == 0L) == 1L,
            length(it) == max(a$solve), all(it == tapply(a$iter, a$solve, max)[-1L] + 1L))
  # Assess how often a previous full set of derivatives could be reused
  # with an exact predictor match. No caching is performed here.
  eta <- lapply(x$predictors, as.double)
  prior <- vapply(seq_along(eta), function(i) {
    prev <- which(seq_along(eta) < i & a$deriv == 1L)
    hit <- vapply(eta[prev], identical, logical(1L), y = eta[[i]], num.eq = FALSE)
    max(c(0L, prev[hit]))
  }, integer(1L))
  a <- data.frame(case = label, call = seq_len(nrow(a)), a, prior)
  # Nested timers are included in 'conditional'. Subtract them once.
  a$conditional_other <- with(a, conditional - quadrature - probability - lgamma - packed)
  a$other <- with(a, seconds - grid - points - shift - conditional - moments - project)
  total <- x$time[["elapsed"]]
  main <- total - sum(x$post)
  stopifnot(min(a$other, a$conditional_other) >= -1e-5, sum(a$seconds) <= main + 0.01)
  fit <- data.frame(case = label, rank = r, n = x$n, J = x$J, nodes = x$nodes,
      threads = x$threads, backend = x$parallel, p = ncol(x$final), coef = length(x$par),
      sp = length(x$sp), iterations = x$iterations, solves = length(it), calls = nrow(a),
      hessians = sum(a$deriv == 1L), repeats = sum(prior > 0L),
      repeat_ll = sum(a$seconds[prior > 0L]),
      total, main, null = x$post[["null"]], accuracy = x$post[["accuracy"]],
      ll = sum(a$seconds), setup_ll = a$seconds[1L],
      first_ll = sum(a$seconds[a$solve == 1L]),
      median_hessian = median(a$seconds[a$deriv == 1L]),
      grid = sum(a$grid), points = sum(a$points), shift = sum(a$shift),
      conditional = sum(a$conditional), quadrature = sum(a$quadrature),
      probability = sum(a$probability), lgamma = sum(a$lgamma), packed = sum(a$packed),
      conditional_other = sum(a$conditional_other), moments = sum(a$moments),
      project = sum(a$project), other = sum(a$other), deviance = x$deviance,
      null_deviance = x$null_deviance, sd = x$sd, as.list(err))
  list(fit = fit, calls = a)
}
all_cases <- lapply(c("mixed4", "mixed5", "large4", "large5"), summary_case)
for (key in c("fit", "calls")) {
  x <- do.call(rbind, lapply(all_cases, "[[", key))
  write.csv(x, file.path(out, paste0(key, ".csv")), row.names = FALSE)
  if (key == "fit") print(x, digits = 5)
}
probes <- read.csv(file.path(runs, "probes.csv"))
stopifnot(nrow(probes) == 72L, all(table(probes$J, probes$rank, probes$mixed,
                                       probes$order, probes$rep) == 1L))
write.csv(probes, file.path(out, "probes.csv"), row.names = FALSE)
