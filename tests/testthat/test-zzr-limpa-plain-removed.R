library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR limpa-plain-removed", { zrGo("limpa-plain-removed", "prot_dia_limpa", c("KO_vs_WT"), character(0), "plain", "own", "", reopen = FALSE, report = TRUE, change = TRUE) })
