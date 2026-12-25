library(testthat)
source(testthat::test_path("zz6-prot-body.R"))
test_that("prot_tmt archive then a new import", zz6Import("prot_tmt"))
