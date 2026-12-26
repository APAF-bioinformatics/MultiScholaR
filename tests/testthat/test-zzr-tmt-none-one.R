library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR tmt-none-one", { zrGo("tmt-none-one", "prot_tmt", character(0), c("HET_vs_WT"), "copied", "own", "readd", reopen = TRUE, report = TRUE, change = TRUE) })
