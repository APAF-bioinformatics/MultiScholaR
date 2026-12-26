library(testthat)
source(testthat::test_path("zzk-same.R"), local = TRUE)
test_that("ZZK same lfq", { zkSame("prot_lfq") })
