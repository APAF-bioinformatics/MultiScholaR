library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN lists lipid", znOmicsLists(.uxn_wide("lipidomics"), "listslipid"))
