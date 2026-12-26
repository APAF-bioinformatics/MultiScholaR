library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-noload", { zrGo("dia-noload", "prot_dia", c("KO_vs_WT"), c("HET_vs_WT"), "copied", "none", "delete", reopen = FALSE, report = FALSE, change = TRUE) })
