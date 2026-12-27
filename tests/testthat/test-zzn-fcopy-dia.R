library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN fcopy dia", znFailedCopy(.uxn_prot("prot_dia"), "fcopydia"))
