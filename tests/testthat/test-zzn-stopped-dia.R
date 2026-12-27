library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN stopped dia", znStopped(.uxn_prot("prot_dia"), "stoppeddia"))
