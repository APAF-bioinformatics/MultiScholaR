Sys.setenv(ZZJ_SAME = "1")
library(testthat)
source(testthat::test_path("zzj-journeys.R"), local = TRUE)
test_that("ZZJ empty metab applied", { zzjEmpty("metab", "applied") })
