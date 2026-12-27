library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA limpa", zaJourney(.uxn_prot("prot_dia_limpa"), .uxn_prot("prot_dia_limpa"), "limpa"))
