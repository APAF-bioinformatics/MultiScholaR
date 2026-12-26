library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-noload", { zrGo("dia-noload", "prot_dia", "KO_vs_WT", "HET_vs_WT", "copied", "none", "delete", reopen = TRUE, report = TRUE) })
