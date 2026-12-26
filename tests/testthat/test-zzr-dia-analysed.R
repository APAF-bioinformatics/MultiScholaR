library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-analysed", { zrGo("dia-analysed", "prot_dia", character(0), c("HET_vs_WT"), "analysed", "own", "", reopen = FALSE, report = FALSE, change = TRUE) })
