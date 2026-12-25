library(testthat)
source(testthat::test_path("zz6-prot-body.R"))
test_that("prot_tmt sessions through the chooser", zz6Journey("prot_tmt"))
