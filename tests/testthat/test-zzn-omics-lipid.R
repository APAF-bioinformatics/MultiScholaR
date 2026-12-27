library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN omics lipid", znOmics(.uxn_wide("lipidomics"), "omicslipid"))
