library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-plain", { zrGo("dia-plain", "prot_dia", c("KO_vs_WT"), c("HET_vs_KO"), "plain", "own", "", reopen = TRUE, report = TRUE, change = TRUE) })
