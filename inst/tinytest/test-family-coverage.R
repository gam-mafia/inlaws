source("helpers-general-families.R", local = TRUE)
source("helpers-extended-families.R", local = TRUE)

for (f in families) expect_inherits(f, "general.family", info = f$family)
for (f in extended) {
  expect_inherits(f, "extended.family", info = f$family)
  expect_false(inherits(f, "general.family"), info = f$family)
}
for (f in c(families, extended)) {
  expect_true(is.function(f$gratia_diagnostics), info = f$family)
  expect_true(all(c("mu", "wt", "scale", "y", "eta") %in%
                    names(formals(f$gratia_diagnostics))), info = f$family)
}
