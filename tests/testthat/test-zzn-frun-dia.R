library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN frun dia", znFailedRun(.uxn_prot("prot_dia"), "frundia"))
