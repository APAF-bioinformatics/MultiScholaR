library(testthat)
test_that("AUJ lipidomics refusal", aujJourney("lipidomics", "refusal", c("save2","run1"), aujF[["f1"]]))
