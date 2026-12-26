library(testthat)
source(testthat::test_path("zzk-wide.R"), local = TRUE)
test_that("ZZK wide metab", { zkWide("metabolomics") })
