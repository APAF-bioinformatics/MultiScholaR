library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR lfq-path-removed", { zrGo("lfq-path-removed", "prot_lfq", c("KO_vs_WT"), character(0), "plain", "path", "", reopen = FALSE, report = FALSE, change = TRUE) })
