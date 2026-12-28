library(testthat)
test_that("AUJ proteomics run-save-export", aujJourney("proteomics", "run-save-export", c("run1","save2","export"), aujF[["f2"]]))
