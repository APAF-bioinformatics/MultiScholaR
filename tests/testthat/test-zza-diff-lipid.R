library(testthat)
source(testthat::test_path("zza.R"), local = TRUE)
test_that("ZZA diff lipid", zaDiff(.uxn_wide("lipidomics"), .uxn_wide("lipidomics"), .uxn_wide("lipidomics"), "diff-lipid"))
