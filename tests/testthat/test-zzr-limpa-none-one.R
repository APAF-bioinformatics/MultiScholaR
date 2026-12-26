library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR limpa-none-one", { zrGo("limpa-none-one", "prot_dia_limpa", character(0), c("HET_vs_WT"), "copied", "own", "delete", reopen = TRUE, report = TRUE, change = TRUE) })
