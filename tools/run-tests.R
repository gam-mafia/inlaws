# Run from the repository root. Build one private installation so that every
# worker sees this checkout even if an older inlaws is installed elsewhere.
args <- commandArgs(trailingOnly = TRUE)
suite <- match.arg(args, c("primary", "secondary", "full"))
workers <- Sys.getenv("TEST_CPUS", "4")
if (!grepl("^[1-9][0-9]*$", workers) || is.na(as.integer(workers))) {
  stop("TEST_CPUS must be a positive integer.")
}
if (!requireNamespace("tinytest", quietly = TRUE)) {
  stop("Install tinytest before running the test suites.")
}

# Select files explicitly. The R CMD check driver would run the primary
# tinytest files twice if we included it in the legacy scripts.
test_files <- function(directory) {
  paths <- list.files(directory, pattern = "^test.*\\.[rR]$", full.names = TRUE)
  if (!length(paths)) {
    stop("No tinytest files found in ", directory)
  }
  paths
}

files <- character()
if (suite != "secondary") {
  legacy <- list.files("tests", pattern = "\\.[rR]$", full.names = TRUE)
  files <- c(
    setdiff(legacy, "tests/tinytest.R"),
    test_files("inst/tinytest")
  )
}
if (suite != "primary") {
  files <- c(files, test_files("tools/secondary-tests"))
}
pattern <- Sys.getenv("TEST_PATTERN", "")
files <- files[grepl(pattern, basename(files))]
if (!length(files)) {
  stop("No matching tests in the ", suite, " suite.")
}

# Parallelise files, keeping each model fit single-threaded.
workers <- min(as.integer(workers), length(files))
Sys.setenv(
  OPENBLAS_NUM_THREADS = 1,
  OMP_NUM_THREADS = 1,
  VECLIB_MAXIMUM_THREADS = 1
)
lib <- tempfile("inlaws-library-")
dir.create(lib)
status <- system2(
  file.path(R.home("bin"), "R"),
  c("CMD", "INSTALL", "--no-multiarch", "--no-docs", "-l", shQuote(lib), ".")
)
if (status != 0L) {
  stop("Installation of the current checkout failed.")
}
Sys.setenv(R_LIBS = paste(c(lib, .libPaths()), collapse = .Platform$path.sep))

run_file <- function(file) {
  start <- proc.time()[["elapsed"]]
  counts <- ""
  failure <- tryCatch({
    if (dirname(file) == "tests") {
      # Older scripts use global state and trace mgcv internals. Preserve the
      # separate R sessions they have under R CMD check until they migrate.
      output <- system2(
        file.path(R.home("bin"), "Rscript"),
        c("--vanilla", shQuote(file)),
        stdout = TRUE,
        stderr = TRUE
      )
      if (!is.null(attr(output, "status"))) {
        stop(paste(output, collapse = "\n"))
      }
    } else {
      suppressPackageStartupMessages(library("inlaws"))
      results <- tinytest::run_test_file(file, verbose = 0, at_home = FALSE)
      counts <- sprintf(" (%d expectations)", length(results))
      if (!length(results)) {
        stop("No expectations recorded.")
      }
      if (!tinytest::all_pass(results)) {
        details <- capture.output(print(results, limit = Inf, nlong = Inf))
        stop(paste(details, collapse = "\n"))
      }
    }
    NULL
  }, error = conditionMessage)

  elapsed <- proc.time()[["elapsed"]] - start
  state <- if (is.null(failure)) "PASS" else "FAIL"
  cat(sprintf("%s %6.1fs  %s%s\n", state, elapsed, file, counts))
  failure
}

run_suite <- function(files, workers) {
  if (workers == 1L) {
    .libPaths(c(lib, .libPaths()))
    return(lapply(files, run_file))
  }
  cluster <- parallel::makeCluster(
    workers, outfile = "", rscript_args = "--vanilla"
  )
  on.exit(parallel::stopCluster(cluster))
  parallel::parLapplyLB(cluster, files, run_file, chunk.size = 1L)
}

cat(sprintf(
  "Running %d %s test files on %d worker(s) with mgcv %s\n",
  length(files), suite, workers, packageDescription("mgcv", fields = "Version")
))
failures <- run_suite(files, workers)
failed <- which(lengths(failures) > 0L)
for (i in failed) {
  message(files[i], "\n", failures[[i]])
}
if (length(failed)) {
  stop(length(failed), " test file(s) failed.")
}
cat("All", length(files), "test files passed.\n")
