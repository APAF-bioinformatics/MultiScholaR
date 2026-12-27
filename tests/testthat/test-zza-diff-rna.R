library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA diff rna", zaDiff(.uxn_rna(), .uxn_rna(), .uxn_rna(), "diff-rna"))
