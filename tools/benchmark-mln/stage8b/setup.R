# Source from the package root with the stage 8a package installed.
suppressPackageStartupMessages(library("inlaws"))
for (file in c("sparse.R", "qmc.R", "integrate.R", "fits.R"))
  source(file.path("tools/benchmark-mln/stage8b", file))
