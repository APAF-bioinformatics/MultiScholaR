library(testthat)
test_that("AUJ lipidomics run-export-rerun-export", aujJourney("lipidomics", "run-export-rerun-export", c("run1","export","run2","export"), aujF[["f2"]]))
