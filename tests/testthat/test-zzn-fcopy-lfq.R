library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN fcopy lfq", znFailedCopy(.uxn_prot("prot_lfq"), "fcopylfq"))
