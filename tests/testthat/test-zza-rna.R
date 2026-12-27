library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA rna", zaJourney(.uxn_rna(), .uxn_rna(), "rna"))
