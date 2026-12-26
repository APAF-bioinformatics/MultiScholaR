library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR q-lfq-order", { zrGo("q-lfq-order", "prot_lfq", c("KO_vs_WT", "HET_vs_WT"), c("HET_vs_WT", "KO_vs_WT"), "copied", "own", "", reopen = TRUE, report = TRUE, change = TRUE, quiet = "yes") })
