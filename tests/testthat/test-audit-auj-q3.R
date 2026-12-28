library(testthat)
options(auj.watch = TRUE)
test_that("AUJ lipidomics save, then run with the saved formula", aujJourney("lipidomics", "Q-save-run2", c("save2", "run2"), aujF[["f2"]]))
