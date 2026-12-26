library(testthat)
source(testthat::test_path("zzk-same.R"), local = TRUE)
test_that("ZZK empty lfq", { zkSame("prot_lfq", empty_only = TRUE) })
