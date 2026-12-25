library(testthat)
source(testthat::test_path("zz3-head-body.R"))
test_that("metabolomics second run after a load", zz5Renorm("metabolomics"))
