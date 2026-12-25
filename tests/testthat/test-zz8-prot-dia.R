library(testthat)
source(testthat::test_path("zz6-prot-body.R"))
source(testthat::test_path("zz8-body.R"))
test_that("prot_dia: load in the window that normalised since; import with and without a load", zz8Prot("prot_dia"))
