library(testthat)
source(testthat::test_path("zz3-head-body.R"))
test_that("lipidomics first-pass design", zz4First("lipidomics", "F"))
test_that("lipidomics estimated k", zz4First("lipidomics", "E"))
