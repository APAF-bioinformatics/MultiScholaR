library(testthat)
source(testthat::test_path("zzn-rds.R"), local = TRUE)
test_that("ZZN rds lipid", znRds("lipidomics", rds = TRUE))
