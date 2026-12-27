library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA metab", zaJourney(.uxn_wide("metabolomics"), .uxn_wide("metabolomics"), "metab"))
