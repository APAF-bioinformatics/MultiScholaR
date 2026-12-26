library(testthat)
source(testthat::test_path("zzk-same.R"), local = TRUE)
test_that("ZZK empty dia", { zkSame("prot_dia", empty_only = TRUE) })
