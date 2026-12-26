library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-copied-removed", { zrGo("dia-copied-removed", "prot_dia", c("KO_vs_WT"), character(0), "copied", "own", "readd", reopen = TRUE, report = TRUE, change = TRUE) })
