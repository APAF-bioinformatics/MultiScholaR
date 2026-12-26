library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR lfq-analysed-removed", { zrGo("lfq-analysed-removed", "prot_lfq", "KO_vs_WT", character(0), "analysed", "own", "", reopen = TRUE, report = TRUE) })
