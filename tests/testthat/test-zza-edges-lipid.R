library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA edges lipid", zaEdges(.uxn_wide("lipidomics"), "edges-lipid", TRUE))
