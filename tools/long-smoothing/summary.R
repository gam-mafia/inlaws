# Read the paired simulations and write summaries for the study.
here <- dirname(sub(
  "^--file=",
  "",
  grep("^--file=", commandArgs(), value = TRUE)
))
source(file.path(here, "core.R"))
read_output <- function(file) read.csv(file.path(out, paste0(file, ".csv")))
save_table <- function(x, file) {
  write.csv(x, file.path(out, paste0(file, ".csv")), row.names = FALSE)
}
rows <- function(x) do.call(rbind, x)
mcse <- function(x) sd(x) / sqrt(length(x))
linear <- function(x) x$edf < 3.05
summary_row <- function(x, name) {
  stopifnot(nrow(x) == reps, all(x$replicate == seq_len(reps)))
  data.frame(
    source = name,
    method = x$method[1],
    replicates = nrow(x),
    linear = sum(linear(x)),
    median_edf = median(x$edf),
    loss = mean(x$loss),
    loss_mcse = mcse(x$loss),
    rmse = sqrt(mean(x$mse)),
    contrast_rmse = sqrt(mean(x$contrast_mse)),
    coverage = mean(x$coverage),
    coverage_mcse = mcse(x$coverage),
    width = mean(x$width)
  )
}
summarise <- function(x, name) {
  rows(lapply(split(x, x$method), summary_row, name))
}
compare <- function(x, y, name, clean = rep(TRUE, nrow(x))) {
  stopifnot(all(x$replicate == y$replicate))
  loss <- x$loss - y$loss
  data.frame(
    source = name,
    method = x$method[1],
    reference = y$method[1],
    n = nrow(x),
    change = mean(loss),
    mcse = mcse(loss),
    clean_n = sum(clean),
    clean_change = mean(loss[clean]),
    clean_mcse = mcse(loss[clean]),
    both_linear = sum(linear(x) & linear(y)),
    only_method = sum(linear(x) & !linear(y)),
    only_reference = sum(!linear(x) & linear(y))
  )
}
labels <- c("pilot", "extra_b", "extra_c")
native <- read_output("native")
stopifnot(nrow(native) == 9L * reps, all(is.finite(native$loss)))
native$warning <- nzchar(native$warnings)
native$flag <- native$convergence != "full convergence"
save_table(
  aggregate(cbind(clean, warning, flag) ~ label + method, native, sum),
  "fit-status"
)
bb <- read_output("bb")
bb$loss <- bb$kl
bb$clean <- !nzchar(bb$warnings) &
  bb$convergence %in% c("full convergence", "ok")
stopifnot(max(bb$error_check, na.rm = TRUE) < 1e-5)
dense <- read_output("target")
expected <- subset(dense, method == "expected_LOO")
results <- paired <- list()
for (label in labels) {
  fits <- native[native$label == label, ]
  v <- read_output(paste0(label, "-values"))
  stopifnot(
    max(v$score_check) < 1e-4,
    max(v$loss_check) < 1e-5,
    max(v$max_score) <= 1e-8
  )
  m <- split(v, v$method)
  ncv <- subset(fits, method == "NCV")
  for (j in seq_len(reps)) {
    a <- v[v$replicate == j, ]
    stopifnot(
      a$exact[a$method == "LOO"] <= min(a$exact) + 1e-4,
      a$loss[a$method == "oracle"] <= min(a$loss) + 1e-5
    )
  }
  results[[label]] <- rbind(
    summarise(v, paste0(label, "_common")),
    summarise(fits, paste0(label, "_native"))
  )
  rows_diff <- lapply(m[setdiff(names(m), "NCV")], function(h) {
    ok <- ncv$clean
    if (h$method[1] %in% c("QNCV", "REML")) {
      ok <- ok & fits$clean[fits$method == h$method[1]]
    }
    compare(h, m$NCV, label, ok)
  })
  paired[[label]] <- rbind(rows(rows_diff), compare(m$LOO, m$search_NCV, label))
}
# All remaining comparisons use the same extra_c draws.
v <- read_output("extra_c-values")
m <- split(v, v$method)
ncv <- subset(native, label == "extra_c" & method == "NCV")
results$expected <- summarise(expected, "extra_c_common")
results$bb <- summarise(bb, "beta_binomial_conditional")
u <- subset(bb, method != "known_REML")
u$coverage <- u$coverage_sp
u$width <- u$width_sp
results$bb_sp <- summarise(u, "beta_binomial_native")
paired$extra <- rbind(
  compare(expected, m$LOO, "extra_c"),
  rows(lapply(split(bb, bb$method), function(h) {
    compare(h, ncv, "extra_c", h$clean & ncv$clean)
  }))
)
save_table(rows(results), "summary")
save_table(rows(paired), "comparisons")

# Compare two predetermined candidates within every data set, independently
# of the selected penalty. Negative differences favour the straight line.
curves <- read_output("extra_c-curves")
line <- subset(curves, sp == max(sp))
fix <- m$fixed_oracle
stopifnot(all(line$replicate == fix$replicate))
choices <- data.frame(
  replicate = line$replicate,
  observed_delta = (line$exact - fix$exact) / 61,
  risk_delta = line$loss - fix$loss,
  linear_native = linear(ncv),
  linear_search = linear(m$search_NCV),
  linear_loo = linear(m$LOO),
  linear_expected = linear(expected),
  linear_oracle = linear(m$oracle),
  loss_loo_minus_fixed = m$LOO$loss - fix$loss,
  loss_native_minus_fixed = ncv$loss - fix$loss,
  native_coverage = ncv$coverage,
  fixed_coverage = fix$coverage
)
save_table(choices, "selection")
print(with(choices, table(observed_delta < 0, risk_delta < 0)))
print(with(choices, table(linear_native, linear_search, linear_loo)))
print(with(choices, table(linear_loo, linear_expected)))
print(with(
  choices,
  c(
    observed = mean(observed_delta),
    risk = mean(risk_delta),
    observed_sd = sd(observed_delta),
    risk_sd = sd(risk_delta)
  )
))
sampling <- function(x, groups, total) {
  a <- summarise(x, "sampling")
  a$n <- groups
  a$total <- total
  a$per_count_loss <- a$loss / total
  a
}
baseline <- sampling(
  subset(v, method %in% c("LOO", "search_NCV", "oracle")),
  61L,
  60L
)
res <- lapply(c("twice_groups", "four_groups", "four_depth"), function(label) {
  a <- read_output(paste0(label, "-sensitivity"))
  sampling(a, a$n[1], a$total[1])
})
save_table(rbind(baseline, rows(res)), "sampling")

# Describe the same data sets under two smoothing choices.
sim <- generate(subset(design, label == "extra_c"), reps)
basis <- make_design(sim)
estimate <- function(i, sp) {
  z <- evaluate(response(sim, i, basis), sp, exact = FALSE, details = TRUE)
  z$p[, 3] - z$p[, 1]
}
ids <- which(linear(ncv))
if (length(ids)) {
  average <- function(x) {
    rowMeans(vapply(ids, function(i) estimate(i, x$sp[i]), numeric(61)))
  }
  site <- data.frame(
    x = unique(sim$data$x),
    truth = sim$truth[, 3] - sim$truth[, 1],
    NCV = average(ncv),
    fixed = average(fix),
    n = length(ids)
  )
  save_table(site, "site-estimates")
}
capture.output(sessionInfo(), file = file.path(out, "session.txt"))
