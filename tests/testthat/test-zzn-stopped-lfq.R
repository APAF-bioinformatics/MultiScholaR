library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN stopped lfq", znStopped(.uxn_prot("prot_lfq"), "stoppedlfq"))
