library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR tmt-plain-removed", { zrGo("tmt-plain-removed", "prot_tmt", c("KO_vs_WT"), character(0), "plain", "own", "", reopen = TRUE, report = TRUE, change = TRUE) })
