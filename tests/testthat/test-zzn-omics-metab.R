library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN omics metab", znOmics(.uxn_wide("metabolomics"), "omicsmetab"))
