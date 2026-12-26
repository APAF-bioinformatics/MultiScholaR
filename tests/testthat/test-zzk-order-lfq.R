library(testthat)
source(testthat::test_path("zzk-same.R"), local = TRUE)
test_that("ZZK order lfq", { zkSame("prot_lfq", da_first = FALSE) })
