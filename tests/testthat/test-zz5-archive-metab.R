library(testthat)
source(testthat::test_path("zz3-head-body.R"))
test_that("metabolomics archive then a new import", zz5Archive("metabolomics"))
