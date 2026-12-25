library(testthat)
source(testthat::test_path("zz6-prot-body.R"))
source(testthat::test_path("zz11-body.R"))
test_that("prot_dia: other data imported after a load", zz11Import("prot_dia"))
