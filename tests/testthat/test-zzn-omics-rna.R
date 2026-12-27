library(testthat)
source(testthat::test_path("zzn.R"), local = TRUE)
test_that("ZZN omics rna", znOmics(.uxn_rna(), "omicsrna"))
