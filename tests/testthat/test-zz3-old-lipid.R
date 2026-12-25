library(testthat)
source(testthat::test_path("zz3-old-body.R"))
test_that("lipidomics, the testers version", zz3Make("lipidomics"))
