library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA edges dia", zaEdges(.uxn_prot("prot_dia"), "edges-dia", FALSE))
