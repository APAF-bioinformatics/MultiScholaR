library(testthat)
source(testthat::test_path("zz3-head-body.R"))
test_that("metabolomics, projects of the testers version", zz3Old("metabolomics"))
