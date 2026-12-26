library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-none-one", { zrGo("dia-none-one", "prot_dia", character(0), "HET_vs_WT", "copied", "own", "delete", reopen = TRUE, report = TRUE) })
