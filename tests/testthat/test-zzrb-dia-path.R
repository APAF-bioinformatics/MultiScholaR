library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-path", { zrGo("dia-path", "prot_dia", c("KO_vs_WT"), c("HET_vs_WT"), "plain", "path", "", reopen = FALSE, report = FALSE, change = TRUE) })
