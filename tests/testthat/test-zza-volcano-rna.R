library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA volcano rna", zaVolcano(.uxn_rna(), .uxn_rna(), "volcano-rna"))
