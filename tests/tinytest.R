if (requireNamespace("tinytest", quietly = TRUE)) {
  results <- tinytest::test_package("inlaws", verbose = 1)

  # A script that records no expectations can otherwise pass unnoticed.
  directory <- system.file("tinytest", package = "inlaws", mustWork = TRUE)
  files <- list.files(directory, pattern = "^test.*\\.[rR]$")
  tested <- vapply(results, attr, character(1), which = "file")
  stopifnot(length(files) > 0L, all(files %in% basename(tested)))
}
