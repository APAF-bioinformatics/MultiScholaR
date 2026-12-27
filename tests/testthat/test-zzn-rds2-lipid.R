library(testthat)
source(testthat::test_path("zzn-rds2.R"), local = TRUE)
test_that("ZZN rds2 lipid", znRds("lipidomics", rds = TRUE))
