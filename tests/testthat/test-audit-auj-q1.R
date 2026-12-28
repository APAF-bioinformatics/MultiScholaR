library(testthat)
options(auj.watch = TRUE)
test_that("AUJ proteomics save, then run with the other formula", aujJourney("proteomics", "Q-save-run1", c("save2", "run1"), aujF[["f1"]]))
