# Rscript --vanilla tools/long-strength/baseline.R RESULTS STAGE3_RESULTS
# Independent samples at the same amplitude. Both estimate concentration.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
current <- read.csv(file.path(args[1], "intervals.csv"))
prior <- read.csv(file.path(args[2], "intervals.csv"))
keys <- c(
  "method",
  "target",
  "type",
  "n",
  "coverage",
  "mcse",
  "width",
  "width_mcse",
  "rmse"
)
a <- prior[prior$id == "dm_two61", keys]
b <- current[
  current$id == "b04" & current$mode == "estimated" & current$amplitude == .4,
  keys
]
tab <- merge(a, b, by = keys[1:3], suffixes = c("_61", "_241"))
stopifnot(nrow(tab) == nrow(a), nrow(tab) == nrow(b), nrow(tab) > 0)
tab <- transform(
  tab,
  change = coverage_241 - coverage_61,
  mcse = sqrt(mcse_61^2 + mcse_241^2),
  width_change = width_241 - width_61,
  width_mcse = sqrt(width_mcse_61^2 + width_mcse_241^2)
)
write.csv(tab, file.path(args[1], "baseline.csv"), row.names = FALSE)
print(
  subset(
    tab,
    type == "model_sp" & target %in% c("log_ca", "log_ba", "log_phi"),
    select = c(method, target, coverage_61, coverage_241, change, mcse)
  ),
  digits = 4
)
