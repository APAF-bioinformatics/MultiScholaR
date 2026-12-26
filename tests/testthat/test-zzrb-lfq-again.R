library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR lfq-again", { zrGo("lfq-again", "prot_lfq", "KO_vs_WT", character(0), "plain", "none", reopen = TRUE, report = FALSE, change = FALSE, again = "HET_vs_WT") })
