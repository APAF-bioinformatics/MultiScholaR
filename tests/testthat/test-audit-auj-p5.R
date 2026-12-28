library(testthat)
test_that("AUJ proteomics save-export-only", aujJourney("proteomics", "save-export-only", c("save2","export"), aujF[["f2"]]))
