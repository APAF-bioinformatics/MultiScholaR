library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN fcopy limpa", znFailedCopy(.uxn_prot("prot_dia_limpa"), "fcopylimpa"))
