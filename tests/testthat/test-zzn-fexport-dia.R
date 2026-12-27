library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN fexport dia", znFailedExport(.uxn_prot("prot_dia"), "fexportdia"))
