library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA lipid", zaJourney(.uxn_wide("lipidomics"), .uxn_wide("lipidomics"), "lipid"))
