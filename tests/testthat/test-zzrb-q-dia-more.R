library(testthat)
source(testthat::test_path("zzr.R"), local = TRUE)
test_that("ZZR q-dia-more", { zrGo("q-dia-more", "prot_dia", c("KO_vs_WT"), c("KO_vs_WT", "HET_vs_WT"), "copied", "own", "", reopen = FALSE, report = TRUE, change = TRUE, quiet = "yes") })
