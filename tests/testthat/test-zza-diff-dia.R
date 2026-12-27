library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA diff dia", zaDiff(.uxn_prot("prot_dia"), .uxn_prot("prot_dia"), .uxn_prot("prot_dia"), "diff-dia"))
