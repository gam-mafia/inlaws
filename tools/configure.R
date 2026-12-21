# Unix builds try R's C compiler and linker flags first, including on
# Linux. Only macOS needs a second candidate. Windows uses Makevars.win.
# See Writing R Extensions, OpenMP support, and Ivan Krylov's advice in
# https://github.com/Rdatatable/data.table/issues/7204#issuecomment-3110935463
template <- readLines("src/Makevars.in")
makevars <- function(flags, libs = flags) {
  lines <- sub("@OPENMP_CFLAGS@", flags, template, fixed = TRUE)
  sub("@OPENMP_LIBS@", libs, lines, fixed = TRUE)
}

# Each attempt uses a new directory so that make cannot reuse an object
# built with different flags. A separate R process also isolates runtime
# initialization failures from the installer. Allow a one-thread team.
probe <- function(settings, label) {
  cat("Checking OpenMP with ", label, " ... ", sep = "")
  path <- tempfile("inlaws-omp-")
  dir.create(path)
  old <- setwd(path)
  on.exit(setwd(old))
  writeLines(settings, "Makevars")
  writeLines(c(
    "#ifndef _OPENMP",
    "#error OpenMP is disabled",
    "#endif",
    "#include <omp.h>",
    "void inlaws_probe(int *result) {",
    "    int total = 0;",
    "    #pragma omp parallel for num_threads(2) schedule(static) reduction(+:total)",
    "    for (int i = 0; i < 4; ++i)",
    "        total += omp_get_num_procs() > 0 && omp_get_thread_num() >= 0 ? i : 0;",
    "    *result = total;",
    "}"
  ), "probe.c")
  writeLines(c(
    'dll <- dyn.load(paste0("probe", .Platform$dynlib.ext), now = TRUE)',
    'fun <- getNativeSymbolInfo("inlaws_probe", dll)',
    'stopifnot(.C(fun, integer(1L))[[1L]] == 6L)'
  ), "run.R")
  run <- function(program, args) {
    system2(file.path(R.home("bin"), program), args,
            stdout = FALSE, stderr = FALSE) == 0L
  }
  ok <- run("R", c("CMD", "SHLIB", "probe.c")) &&
    run("Rscript", c("--vanilla", "run.R"))
  cat(if (ok) "yes\n" else "no\n")
  ok
}

# Leave the Make macro unexpanded. R CMD SHLIB and the final build must
# resolve it with the same Makeconf, site and user settings.
configure_openmp <- function(os, disabled) {
  standard <- makevars("$(SHLIB_OPENMP_CFLAGS)")
  if (!disabled) {
    if (probe(standard, "R's SHLIB_OPENMP_CFLAGS")) return(standard)
    if (os == "Darwin") {
      apple <- makevars("-Xclang -fopenmp", "-lomp")
      if (probe(apple, "Apple Clang and libomp")) return(apple)
    }
  }
  cat("Building inlaws without OpenMP.\n")
  c(makevars(""), "PKG_CPPFLAGS = -DMLN_SERIAL")
}

disabled <- "--disable-openmp" %in% commandArgs(trailingOnly = TRUE)
settings <- configure_openmp(Sys.info()[["sysname"]], disabled)
writeLines(settings, "src/Makevars")
