library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA lfq", zaJourney(.uxn_prot("prot_lfq"), .uxn_prot("prot_lfq"), "lfq"))
