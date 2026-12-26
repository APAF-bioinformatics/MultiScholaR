Sys.setenv(ZZJ_SHOW = "1")
library(testthat)
source(testthat::test_path("zzj-journeys.R"), local = TRUE)
test_that("ZZJ empty rna skip", { zzjEmpty("rna", "skip") })
