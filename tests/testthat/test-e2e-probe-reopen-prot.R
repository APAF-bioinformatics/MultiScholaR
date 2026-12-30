library(testthat)
test_that("PROBE proteomics reopen after a changed-design folder import", {
  skip_if_no_e2e_browser()
  PROBE_CASE <<- "prot-reopen"
  probeReopenJourney("proteomics", "prot_lfq", "tile-proteomics", "PROBE-prot-reopen")
  expect_true(TRUE)
})
