library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA reopen dia", zaReopen(.uxn_prot("prot_dia"), "reopen-dia"))
