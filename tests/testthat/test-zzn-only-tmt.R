library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN only tmt", znOnly(.uxn_prot("prot_tmt"), "onlytmt"))
