library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR limpa-dir", { zrGo("limpa-dir", "prot_dia_limpa", character(0), character(0), "copied", "none", "", reopen = TRUE, report = TRUE, change = FALSE) })
