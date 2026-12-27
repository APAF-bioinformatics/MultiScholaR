library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA edges rna", zaEdges(.uxn_rna(), "edges-rna", FALSE))
