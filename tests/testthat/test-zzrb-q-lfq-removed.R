library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR q-lfq-removed", { zrGo("q-lfq-removed", "prot_lfq", c("KO_vs_WT", "HET_vs_WT"), character(0), "copied", "own", "readd", reopen = FALSE, report = TRUE, change = TRUE, quiet = "yes") })
