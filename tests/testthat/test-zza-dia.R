library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA dia", zaJourney(.uxn_prot("prot_dia"), .uxn_prot("prot_dia"), "dia"))
