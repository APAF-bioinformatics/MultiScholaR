library(testthat)
source(testthat::test_path("zzk-arch.R"), local = TRUE)
test_that("ZZK arch lipid", { zkArch("lipid") })
