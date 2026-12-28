library(testthat)
test_that("AUJ proteomics run-export-rerun-export", aujJourney("proteomics", "run-export-rerun-export", c("run1","export","run2","export"), aujF[["f2"]]))
