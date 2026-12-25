library(testthat)
source(testthat::test_path("zz3-head-body.R"))
test_that("lipidomics new import after a load", zz4Stale("lipidomics"))
