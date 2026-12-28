library(testthat)
test_that("AUJ lipidomics run-save-run-export", aujJourney("lipidomics", "run-save-run-export", c("run1", "save0", "run1", "export"), aujF[["f1"]]))
