library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR lfq-fewer", { zrGo("lfq-fewer", "prot_lfq", c("KO_vs_WT", "HET_vs_WT"), "HET_vs_WT", "copied", "own", "readd", reopen = TRUE, report = TRUE) })
