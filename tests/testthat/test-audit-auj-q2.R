library(testthat)
options(auj.watch = TRUE)
test_that("AUJ proteomics save, then run with the saved formula", aujJourney("proteomics", "Q-save-run2", c("save2", "run2"), aujF[["f2"]]))
