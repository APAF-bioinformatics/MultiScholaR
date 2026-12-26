library(testthat)
source(testthat::test_path("zzk-same.R"), local = TRUE)
test_that("ZZK same dia", { zkSame("prot_dia") })
