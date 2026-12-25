library(testthat)
source(testthat::test_path("zz6-prot-body.R"))
source(testthat::test_path("zz7-prot-report.R"))
test_that("prot_dia report after a load into an empty project", zz7Report("prot_dia"))
