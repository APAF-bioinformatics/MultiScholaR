library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR tmt-dir", { zrGo("tmt-dir", "prot_tmt", character(0), character(0), "copied", "none", "", reopen = TRUE, report = TRUE, change = FALSE) })
