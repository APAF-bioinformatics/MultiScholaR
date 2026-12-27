library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN lists metab", znOmicsLists(.uxn_wide("metabolomics"), "listsmetab"))
