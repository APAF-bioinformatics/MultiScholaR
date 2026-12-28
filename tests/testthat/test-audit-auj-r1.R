library(testthat)
test_that("AUJ proteomics run-save-run-export", aujJourney("proteomics", "run-save-run-export", c("run1", "save0", "run1", "export"), aujF[["f1"]]))
