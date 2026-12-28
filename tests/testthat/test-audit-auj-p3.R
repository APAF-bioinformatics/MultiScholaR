library(testthat)
test_that("AUJ proteomics run-export-save", aujJourney("proteomics", "run-export-save", c("run1","export","save2"), aujF[["f2"]]))
