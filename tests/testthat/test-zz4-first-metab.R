library(testthat)
source(testthat::test_path("zz3-head-body.R"))
test_that("metabolomics first-pass design", zz4First("metabolomics", "F"))
test_that("metabolomics estimated k", zz4First("metabolomics", "E"))
