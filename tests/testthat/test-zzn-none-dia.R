library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN none dia", znNone(.uxn_prot("prot_dia"), "nonedia"))
