library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR dia-again-none", { zrGo("dia-again-none", "prot_dia", character(0), character(0), "plain", "none", reopen = TRUE, report = FALSE, change = FALSE, again = "HET_vs_WT") })
