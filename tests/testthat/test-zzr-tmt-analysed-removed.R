library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR tmt-analysed-removed", { zrGo("tmt-analysed-removed", "prot_tmt", c("KO_vs_WT"), character(0), "analysed", "own", "", reopen = TRUE, report = FALSE, change = TRUE) })
