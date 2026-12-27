library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA tmt", zaJourney(.uxn_prot("prot_tmt"), .uxn_prot("prot_tmt"), "tmt"))
