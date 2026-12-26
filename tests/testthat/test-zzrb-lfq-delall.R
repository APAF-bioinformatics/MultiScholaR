library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR lfq-delall", { zrGo("lfq-delall", "prot_lfq", c("KO_vs_WT"), c("HET_vs_WT"), "copied", "none", "delall", reopen = FALSE, report = TRUE, change = TRUE) })
