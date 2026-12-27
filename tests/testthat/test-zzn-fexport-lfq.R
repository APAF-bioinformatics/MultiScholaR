library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN fexport lfq", znFailedExport(.uxn_prot("prot_lfq"), "fexportlfq"))
