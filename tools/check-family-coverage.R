# Run from the checkout root. The test fixtures are the inventory. Read
# their constructor calls without loading inlaws or depending on pkgdown.
lines <- function(path) readLines(path, encoding = "UTF-8", warn = FALSE)
same <- function(actual, expected, what) {
  missing <- setdiff(expected, actual)
  extra <- setdiff(actual, expected)
  if (length(missing) || length(extra)) {
    stop(what, " does not match the family inventory.",
         "\nMissing: ", toString(missing), "\nUnexpected: ", toString(extra))
  }
}

constructors <- function(type) {
  file <- paste0("inst/tinytest/helpers-", type, "-families.R")
  expr <- parse(file = file)[[1L]]
  stopifnot(identical(expr[[1L]], as.name("<-")),
            identical(expr[[3L]][[1L]], as.name("list")))
  calls <- as.list(expr[[3L]])[-1L]
  unique(vapply(calls, function(x) as.character(x[[1L]]), ""))
}
general <- constructors("general")
extended <- constructors("extended")
stopifnot(!length(intersect(general, extended)))
families <- c(general, extended)
helpers <- c("adjacent_category_formula", "logistic_normal_formula",
             "multinomial_logistic_normal_formula",
             "multinomial_logistic_normal_pool",
             "multinomial_logistic_normal_center",
             "multinomial_logistic_normal_covariance",
             "multinomial_logistic_normal_loadings",
             "multinomial_logistic_normal_scores",
             "multinomial_logistic_normal_log_mass",
             "predict_ordbeta", "predict_zoibetals", "censoring_process",
             "grouped_response_draws", "predict_multinomial_long",
             "predict_dirmult_long", "long_nei", "multinomial_long_nei",
             "long_jackknife_covariance", "n_compositions", "composition_bic")
aliases <- c("betabinomial", "gpd", "dirichlet_multinomial")
exports <- sub("^export[(](.*)[)]$", "\\1", grep("^export[(]", lines("NAMESPACE"), value = TRUE))
same(exports, c(families, aliases, helpers), "NAMESPACE")

# The index lists one topic per help page, even when it has multiple aliases.
index <- lines("_pkgdown.yml")
index <- index[seq.int(match("reference:", index) + 1L, match("articles:", index) - 1L)]
topics <- sub("^ +-[ ]+", "", grep("^ +-[ ]+[^: ]+$", index, value = TRUE))
documented <- unlist(lapply(topics, function(name) {
  rd <- tools::parse_Rd(file.path("man", paste0(name, ".Rd")))
  alias <- vapply(rd, function(x) identical(attr(x, "Rd_tag"), "\\alias"), TRUE)
  unlist(rd[alias], use.names = FALSE)
}))
same(intersect(exports, documented), exports, "Indexed help aliases")

# Only read the constructor column. Names in prose cannot hide a missing row.
column <- function(rows, i) {
  cells <- vapply(strsplit(rows, "|", fixed = TRUE), "[", "", i + 1L)
  matches <- regmatches(cells, gregexpr("`[a-z_]+[(][)]`", cells))
  gsub("[`()]", "", unlist(matches))
}
readme <- grep("^[|]", lines("README.md"), value = TRUE)
same(column(readme, 2L), c(families, aliases), "README")
matrix_rows <- grep("^[|]", lines("vignettes/family-compatibility.qmd"), value = TRUE)
same(column(grep("[|] General [|]", matrix_rows, value = TRUE), 1L), general, "General rows")
same(column(grep("[|] Extended [|]", matrix_rows, value = TRUE), 1L), extended, "Extended rows")
callbacks <- grep("[|] (Both|Lower|Marginal)( via factory)? [|]", matrix_rows, value = TRUE)
same(column(callbacks, 1L), families, "Distribution callbacks")
message("Checked ", length(families), " families and ", length(aliases), " aliases.")
