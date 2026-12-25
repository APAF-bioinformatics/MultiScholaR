library(testthat)
source(testthat::test_path("zz3-head-body.R"))
test_that("lipidomics new import without RUV after a load", zz4StaleNone("lipidomics"))
