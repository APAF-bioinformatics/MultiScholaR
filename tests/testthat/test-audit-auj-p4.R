library(testthat)
test_that("AUJ proteomics save-run-export", aujJourney("proteomics", "save-run-export", c("save2","run1","export"), aujF[["f1"]]))
