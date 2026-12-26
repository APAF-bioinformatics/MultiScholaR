library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR lfq-analysed", { zrGo("lfq-analysed", "prot_lfq", c("KO_vs_WT"), c("HET_vs_WT"), "analysed", "own", "readd", reopen = TRUE, report = FALSE, change = TRUE) })
