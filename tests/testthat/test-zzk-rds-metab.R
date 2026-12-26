library(testthat)
source(testthat::test_path("zzk-wide.R"), local = TRUE)
test_that("ZZK rds metab", { zkWide("metabolomics", rds = TRUE) })
