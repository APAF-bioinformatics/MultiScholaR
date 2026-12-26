library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR limpa-analysed-removed", { zrGo("limpa-analysed-removed", "prot_dia_limpa", c("KO_vs_WT"), character(0), "analysed", "own", "", reopen = TRUE, report = FALSE, change = TRUE) })
