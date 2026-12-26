library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR lfq-plain", { zrGo("lfq-plain", "prot_lfq", character(0), c("HET_vs_WT"), "plain", "own", "", reopen = FALSE, report = TRUE, change = TRUE) })
