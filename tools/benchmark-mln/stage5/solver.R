# Optional finer CPU profile inside mgcv's ncvls for the 1.9-5 release.
# Use a trusted local source tarball. Compile only the instrumented routines
# in a temporary directory. No changes to mgcv or the installed namespaces.
suppressPackageStartupMessages(library("inlaws"))
# Reproduce the original stage 5 path, including mgcv's deletion gradients.
options(inlaws.mln.stage = 4L)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L, packageVersion("mgcv") == "1.9-5")
source("tools/benchmark-mln/stage5/system.R")
source("tools/benchmark-mln/stage5/profile.R")

compile_probe <- function(tarball) {
  path <- tempfile("ncvls-")
  dir.create(path)
  utils::untar(tarball, files = c("mgcv/DESCRIPTION", "mgcv/src/ncv.c", "mgcv/src/mgcv.h"),
               exdir = path)
  old <- setwd(file.path(path, "mgcv", "src"))
  on.exit(setwd(old))
  stopifnot(read.dcf("../DESCRIPTION")[1, "Version"] == "1.9-5")
  src <- readLines("ncv.c")
  pos <- function(pattern) {
    ix <- grep(pattern, src, fixed = TRUE)
    stopifnot(length(ix) == 1L)
    ix
  }
  src <- c(src[1:pos("#include <R.h>")], "#include <time.h>",
           src[pos("int CG("):pos("} /* CG */")],
           src[pos("static inline int i2f("):pos("} /* ncvls */")])
  # Accumulate time inside each CG solve and inside the derivative
  # neighbour loop. The latter visits every ordered predictor triple
  # for every deleted row and log smoothing parameter.
  begin <- pos("int i,one=1,k;")
  src[begin] <- paste(src[begin], "clock_t enter = clock();")
  end <- pos("return(k);")
  src[end] <- paste("solves += clock() - enter;", src[end])
  begin <- pos("p = length(BETA);")
  src[begin] <- paste("clock_t start = clock(), loop = 0, t0; solves = 0;", src[begin])
  begin <- pos("for (i1=i0;i1<m[i];i1++)")
  src[begin] <- paste("t0 = clock();", src[begin])
  end <- pos("/* at this point g contains")
  src[end] <- paste("loop += clock() - t0;", src[end])
  end <- pos("UNPROTECT(5+nlp)")
  src[end] <- paste(
    "clock_t total = clock() - start;",
    "SEXP times = PROTECT(allocVector(REALSXP, 3));",
    "REAL(times)[0] = (double) total / CLOCKS_PER_SEC;",
    "REAL(times)[1] = (double) loop / CLOCKS_PER_SEC;",
    "REAL(times)[2] = (double) solves / CLOCKS_PER_SEC;",
    'setAttrib(kr, install("cpu"), times);',
    "UNPROTECT(1);", src[end])
  # Use a distinct symbol for the instrumented copy of CG.
  src <- gsub("CG(", "probe_cg(", src, fixed = TRUE)
  src <- append(src, "static clock_t solves;", after = pos("#include <time.h>"))
  writeLines(src, "probe.c")
  writeLines("PKG_LIBS = $(BLAS_LIBS) $(FLIBS)", "Makevars")
  status <- system2(file.path(R.home("bin"), "R"), c("CMD", "SHLIB", "probe.c"))
  stopifnot(status == 0L)
  dll <- dyn.load(paste0("probe", .Platform$dynlib.ext))
  getNativeSymbolInfo("ncvls", dll)
}

probe <- compile_probe(args[2L])
measure <- function(path) {
  g <- readRDS(path)
  f <- g$family
  f$qapprox <- TRUE
  f$ncv.block <- Inf
  X <- predict(g, type = "lpmatrix")
  y <- g$y
  n <- nrow(y)
  beta <- coef(g)
  wt <- rep(1, n)
  z <- getFromNamespace(".mln_deriv", "inlaws")(y, fitted(g), wt, f, 3L)
  gh <- getFromNamespace(".mln_gh", "inlaws")
  sys <- penalized_system(g, gh(X, z, f)$lbb)
  dH <- subtract_penalties(gh(X, z, f, sys$db, 2L)$d1H, sys$penalties)
  i <- c(1:3, (n - 2L):n)
  ends <- c(3L, 6L)
  nei <- list(a = i, ma = ends, d = i, md = ends, jackknife = FALSE)
  evaluate <- function(family) {
    cv <- family$ncv(X, y, wt, nei, beta, family, z, H = sys$H, Hi = sys$V,
                     dH = dH, db = sys$db, deriv = 1L)
    list(value = c(cv$NCV, cv$NCV1, cv$Vg, attr(cv$NCV, "eta.cv"),
                   attr(cv$NCV, "deta.cv"), cv$cg.iterations),
         times = attr(cv$cg.iterations, "cpu"))
  }
  ref <- evaluate(f)
  private <- profile_family(f)
  env <- environment(private$ncv)
  target <- environment(env$.profile_gamlss_ncv)
  target$C_ncvls <- probe
  reps <- lapply(1:3, function(r) {
    a <- evaluate(private)
    diff <- max(abs(ref$value - a$value))
    t <- a$times
    stopifnot(is.finite(diff), diff < 1e-7, length(t) == 3L, t[1L] >= sum(t[-1L]))
    data.frame(J = ncol(y), n, rank = f$rank, predictors = f$nlp,
               directions = ncol(sys$db), folds = length(ends), replicate = r,
               total_cpu = t[1L], derivative_loop_cpu = t[2L], cg_cpu = t[3L],
               derivative_loop_pct = 100 * t[2L] / t[1L], cg_pct = 100 * t[3L] / t[1L],
               max_diff = diff)
  })
  do.call(rbind, reps)
}

keys <- c(paste0("30-105-mln", 0:2), "70-180-mln0")
paths <- file.path(args[1L], paste0(keys, "-efs-timed.rds"))
results <- do.call(rbind, lapply(paths, measure))
print(results)
write.csv(results, file.path(args[1L], "solver.csv"), row.names = FALSE)
