library(testthat)
source(testthat::test_path("zz3-old-body.R"))
test_that("metabolomics, the testers version", zz3Make("metabolomics"))
