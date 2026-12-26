library(testthat)
source(testthat::test_path("zzk-oldprot.R"), local = TRUE)
test_that("ZZK old prot dia", { zkOldProt("prot_dia") })
