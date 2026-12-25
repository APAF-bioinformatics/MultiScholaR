library(testthat)
source(testthat::test_path("zz6-prot-body.R"))
test_that("prot_lfq archive then a new import", zz6Import("prot_lfq"))
