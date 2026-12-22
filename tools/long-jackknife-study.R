# From the Inlaws checkout, run
# Rscript --vanilla tools/long-jackknife-study.R /path/to/results 400 3
# Arguments are the output directory, replicates per scenario and workers.
# Average the coverage and width of pointwise 95% delta-method intervals
# over groups and data sets. Use the independent data sets to estimate
# the Monte Carlo standard error (MCSE).
# Methods with suffix _sp include smoothing parameter uncertainty. Results
# marked clean exclude warnings and incomplete outer convergence. Each run
# writes design.csv, fits.csv, paired.csv, sites.csv and summary.csv.
# Every fit selects the smoothing parameter by leaving out one composition.
# Each paired comparison uses the same counts, fitted means and penalty.
library("mgcv")
pkgload::load_all(".", export_all = FALSE)

args <- commandArgs(trailingOnly = TRUE)
if (!length(args)) stop("Supply an output directory")
out <- args[1L]
reps <- if (length(args) >= 2L) as.integer(args[2L]) else 50L
workers <- if (length(args) >= 3L) as.integer(args[3L]) else 1L
stopifnot(reps >= 2L, workers >= 1L)
dir.create(out, showWarnings = FALSE, recursive = TRUE)

scenario <- function(label, seed, n = 61L, total = 60L, categories = 3L, k = 6L,
                     shape = "pilot", noise = "none", model = "multinomial") {
  data.frame(label, seed, n, total, categories, k, shape, noise, model)
}
# Reusing a seed across models or basis sizes pairs the generated responses.
design <- rbind(
  scenario("pilot", 202701),
  scenario("small", 202702, n = 31),
  scenario("large", 202703, n = 121),
  scenario("low_total", 202704, total = 10),
  scenario("high_total", 202705, total = 200),
  scenario("five_categories", 202706, categories = 5),
  scenario("larger_basis", 202701, k = 11),
  scenario("near_linear", 202707, shape = "linear"),
  scenario("rough", 202708, shape = "rough"),
  scenario("rough_larger_basis", 202708, shape = "rough", k = 11),
  scenario("extra_b", 202702, noise = "b"),
  scenario("extra_c", 202709, noise = "c"),
  scenario("dm_as_multinomial", 202710, noise = "dirichlet"),
  scenario("dm", 202710, noise = "dirichlet", model = "dirmult"),
  scenario("dm_small", 202711, n = 31, noise = "dirichlet", model = "dirmult"),
  scenario("dm_five", 202712, categories = 5, noise = "dirichlet", model = "dirmult"),
  scenario("extra_b_as_dm", 202702, noise = "b", model = "dirmult")
)

# Unpenalised category effects and a single smooth of the c:a log ratio.
# The same six-knot pilot curve can be fitted with six or eleven knots.
generate <- function(s, reps) {
  set.seed(s$seed)
  n <- s$n
  J <- s$categories
  x <- seq(0, 1, length.out = n)
  knots <- seq(0, 1, length.out = 6)
  curve <- splinefun(knots, sin(2 * pi * knots), method = "natural")(x)
  f <- switch(s$shape, pilot = 0.8 * curve, linear = x - 0.5 + 0.05 * curve,
              rough = 0.8 * sin(4 * pi * x))
  odds <- cbind(1, exp(-0.1), exp(-0.25 + f))
  if (J == 5) odds <- cbind(odds, exp(-0.5), exp(0.25))
  truth <- odds / rowSums(odds)
  d <- data.frame(id = rep(seq_len(n), each = J), x = rep(x, each = J),
                  taxon = factor(rep(letters[seq_len(J)], n)))
  d$v <- as.numeric(d$taxon == "c")
  # Extra variation changes only the chosen category's probability and
  # preserves the split of the remainder. The Dirichlet changes all splits.
  counts <- replicate(reps, {
    p <- truth
    if (s$noise == "dirichlet") {
      p[] <- rgamma(length(p), shape = 12 * p)
    } else if (s$noise != "none") {
      j <- match(s$noise, letters)
      p[, j] <- rbeta(n, 1.5 * truth[, j], 1.5 * (1 - truth[, j]))
      p[, -j] <- truth[, -j] * (1 - p[, j]) / (1 - truth[, j])
    }
    as.vector(vapply(seq_len(n), function(i)
      drop(rmultinom(1L, s$total, p[i, ])), integer(J)))
  })
  list(data = d, truth = truth, counts = counts)
}

measure <- function(s, d, truth, check) {
  dm <- s$model == "dirmult"
  k <- s$k
  form <- y ~ taxon + s(x, by = v, bs = "cr", k = k, pc = 0.5)
  if (dm) form <- list(form, ~ 1)
  fam <- if (dm) dirmult_long else multinomial_long
  fit <- function(scale) {
    gam(form, data = d, family = fam(d$id, d$taxon), method = "NCV",
        knots = list(x = seq(0, 1, length.out = k)),
        nei = long_nei(d$id, d$taxon, jackknife = TRUE, jackknife_scale = scale))
  }
  m <- fit("probability")
  if (isFALSE(m$converged) || is.null(m$Vc) || any(!is.finite(coef(m))))
    stop("Incomplete fit or smoothing covariance")
  # Compute the default method on the same fit. Cross-check the calculation
  # with an independent default fit on the first replicate of each scenario.
  J <- long_jackknife_covariance(m)
  E <- m$Ve
  P <- attr(E, "Vp")
  W <- vcov(m, unconditional = TRUE) - vcov(m)
  J0 <- get("pdef", asNamespace("mgcv"))(J)
  a <- sum(diag(J0)) / sum(diag(E))
  default <- J0 + a * (P - E)
  if (check) {
    f <- fit("coefficient")
    stopifnot(max(abs(coef(f) - coef(m))) < 1e-7,
              max(abs(vcov(f) - default)) < 1e-6,
              max(abs(vcov(f, unconditional = TRUE) - default - W)) < 1e-6)
  }
  covs <- list(raw = J, coefficient = default, probability = vcov(m),
               coefficient_sp = default + W, probability_sp = vcov(m, unconditional = TRUE))
  p <- if (dm) predict_dirmult_long(m)[, 1L] else predict_multinomial_long(m)
  X <- model.matrix(m)
  if (dm) X[, -attr(X, "lpi")[[1L]]] <- 0
  D <- p * (X - rowsum(p * X, d$id)[d$id, , drop = FALSE])
  i <- which(d$taxon == "a")
  C <- rbind(D[i+1, ] - D[i, ], D[i+2, ] - D[i, ])
  err <- c(p[i+1] - p[i], p[i+2] - p[i]) - c(truth[, 2:3] - truth[, 1])
  se <- vapply(covs, function(V) sqrt(rowSums((C %*% V) * C)), numeric(length(err)))
  if (any(!is.finite(c(err, se)))) stop("Non-finite estimates")
  list(err = err, se = se, sp = unname(m$sp), edf = sum(m$edf), coefficient = a,
       probability = attr(E, "inv.learn"), convergence = m$outer.info$conv,
       issues = unlist(m$warn))
}

run_batch <- function(task) {
  s <- task$s
  d <- task$data
  lapply(seq_along(task$id), function(i) {
    d$y <- task$counts[, i]
    messages <- character()
    ans <- tryCatch(withCallingHandlers(measure(s, d, task$truth, task$id[i] == 1L),
      warning = function(w) {
        messages <<- c(messages, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = function(e) list(error = conditionMessage(e)))
    ans$warnings <- unique(c(messages, ans$issues))
    ans
  })
}

summarise <- function(res, s) {
  value <- function(f, field, fallback = "") if (length(f[[field]])) {
    paste(f[[field]], collapse = " | ")
  } else fallback
  flags <- data.frame(label = s$label, replicate = seq_along(res),
    error = vapply(res, value, "", field = "error"),
    warnings = vapply(res, value, "", field = "warnings"),
    convergence = vapply(res, value, "", field = "convergence"))
  valid <- flags$error == ""
  if (!valid[1L]) stop("First replicate failed in ", s$label, ": ", flags$error[1L])
  for (field in c("sp", "edf", "coefficient", "probability"))
    flags[[field]] <- vapply(res, function(f)
      if (is.null(f[[field]])) NA_real_ else f[[field]], 0)
  res <- res[valid]
  clean <- flags$warnings[valid] == "" & flags$convergence[valid] == "full convergence"
  methods <- colnames(res[[1L]]$se)
  site <- summary <- paired <- list()
  for (j in 1:2) {
    contrast <- c("b-a","c-a")[j]
    index <- seq_len(s$n) + (j-1L) * s$n
    err <- vapply(res, function(f) f$err[index], numeric(s$n))
    cover <- width <- list()
    for (method in methods) {
      se <- vapply(res, function(f) f$se[index, method], numeric(s$n))
      hit <- abs(err) <= qnorm(.975) * se
      rate <- colMeans(hit)
      cover[[method]] <- rate
      width[[method]] <- 2 * qnorm(.975) * colMeans(se)
      key <- paste(contrast, method)
      site[[key]] <- data.frame(label = s$label, contrast, method,
        x = seq(0, 1, length.out = s$n), bias = rowMeans(err), sd = apply(err, 1, sd),
        coverage = rowMeans(hit), width = 2 * qnorm(.975) * rowMeans(se))
      summary[[key]] <- data.frame(label = s$label, contrast, method,
        fits = sum(valid), clean = sum(clean), coverage = mean(rate),
        mcse = sd(rate) / sqrt(length(rate)), coverage_clean = mean(rate[clean]),
        width = mean(width[[method]]), min_site = min(rowMeans(hit)),
        max_site = max(rowMeans(hit)), rms_bias = sqrt(mean(rowMeans(err)^2)))
    }
    delta <- cover$probability_sp - cover$coefficient_sp
    paired[[j]] <- data.frame(label = s$label, contrast, change = mean(delta),
       mcse = sd(delta) / sqrt(length(delta)), change_clean = mean(delta[clean]),
       width_change = mean(width$probability_sp - width$coefficient_sp))
  }
  list(summary = do.call(rbind, summary), sites = do.call(rbind, site),
       paired = do.call(rbind, paired), fits = flags)
}

run <- function() {
  if (workers > 1L) {
    cl <- parallel::makeCluster(workers)
    on.exit(parallel::stopCluster(cl))
    parallel::clusterEvalQ(cl, {
      library("mgcv")
      pkgload::load_all(".", export_all = FALSE)
      NULL
    })
    parallel::clusterExport(cl, c("run_batch", "measure"))
  }
  write.csv(design, file.path(out, "design.csv"), row.names = FALSE)
  all <- list()
  for (i in seq_len(nrow(design))) {
    s <- design[i, ]
    g <- generate(s, reps)
    batches <- lapply(split(seq_len(reps), ceiling(seq_len(reps) / 10)), function(id)
      list(s = s, id = id, data = g$data, truth = g$truth, counts = g$counts[, id, drop = FALSE]))
    start <- proc.time()[3L]
    ans <- if (workers == 1L) lapply(batches, run_batch) else
      parallel::parLapplyLB(cl, batches, run_batch)
    result <- summarise(do.call(c, unname(ans)), s)
    for (field in names(result)) {
      all[[field]] <- rbind(all[[field]], result[[field]])
      write.csv(all[[field]], file.path(out, paste0(field, ".csv")), row.names = FALSE)
    }
    z <- subset(result$summary, contrast == "c-a" & method == "probability_sp")
    cat(s$label, z$fits, "finite fits,", z$clean, "unflagged, coverage",
        round(z$coverage, 4), "elapsed", round(proc.time()[3L] - start, 2), "s\n")
    flush.console()
  }
}
if (sys.nframe() == 0L) run()
