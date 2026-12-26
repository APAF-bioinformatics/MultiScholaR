library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR q-dia-look", { zrGo("q-dia-look", "prot_dia", c("KO_vs_WT"), c("HET_vs_WT"), "copied", "own", "", reopen = FALSE, report = TRUE, change = TRUE, quiet = "look") })
