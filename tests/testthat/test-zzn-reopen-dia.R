library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN reopen dia", znReopened(.uxn_prot("prot_dia"), "reopendia"))
