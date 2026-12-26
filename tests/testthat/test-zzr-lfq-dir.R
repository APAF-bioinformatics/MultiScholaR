library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR lfq-dir", { zrGo("lfq-dir", "prot_lfq", character(0), character(0), "copied", "none", "", reopen = TRUE, report = TRUE, change = FALSE) })
