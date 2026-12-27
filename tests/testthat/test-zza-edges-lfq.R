library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA edges lfq", zaEdges(.uxn_prot("prot_lfq"), "edges-lfq", TRUE))
