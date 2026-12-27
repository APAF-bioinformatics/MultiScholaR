library(testthat)
source(testthat::test_path("zzn-rds.R"), local = TRUE)
test_that("ZZN rds metab", znRds("metabolomics", rds = TRUE))
