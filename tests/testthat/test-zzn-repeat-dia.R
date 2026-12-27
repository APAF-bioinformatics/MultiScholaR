library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN repeat dia", znRepeated(.uxn_prot("prot_dia"), "repeatdia"))
