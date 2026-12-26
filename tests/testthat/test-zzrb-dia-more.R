library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-more", { zrGo("dia-more", "prot_dia", c("KO_vs_WT"), c("KO_vs_WT", "HET_vs_WT"), "copied", "own", "", reopen = TRUE, report = TRUE, change = TRUE) })
