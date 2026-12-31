library(testthat)

source(testthat::test_path("ux-session-figure-empty-journey.R"), local = TRUE)

test_that("E2E LFQ: a session loaded into an empty project keeps the filter's figure for the Copy", {
  .uxg_journey("prot_lfq")
})
