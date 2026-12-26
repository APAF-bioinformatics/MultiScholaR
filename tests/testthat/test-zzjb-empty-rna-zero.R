library(testthat)
source(testthat::test_path("zzj-journeys.R"), local = TRUE)
test_that("ZZJ empty rna zero", { zzjEmpty("rna", "zero") })
