library(testthat)
test_that("AUJ proteomics refusal", aujJourney("proteomics", "refusal", c("save2","run1"), aujF[["f1"]]))
