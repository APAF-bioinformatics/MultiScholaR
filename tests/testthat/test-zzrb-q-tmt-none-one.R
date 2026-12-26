library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR q-tmt-none-one", { zrGo("q-tmt-none-one", "prot_tmt", character(0), c("HET_vs_WT"), "copied", "own", "delall", reopen = FALSE, report = TRUE, change = TRUE, quiet = "yes") })
