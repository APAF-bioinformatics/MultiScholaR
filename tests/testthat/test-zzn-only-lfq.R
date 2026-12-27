library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN only lfq", znOnly(.uxn_prot("prot_lfq"), "onlylfq"))
