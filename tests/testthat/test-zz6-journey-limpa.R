library(testthat)
source(testthat::test_path("zz6-prot-body.R"))
test_that("prot_dia_limpa sessions through the chooser", zz6Journey("prot_dia_limpa"))
