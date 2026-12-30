library(testthat)
test_that("PROBE lipidomics reopen after a changed-design folder import", {
  skip_if_no_e2e_browser()
  PROBE_CASE <<- "lipid-reopen"
  probeReopenJourney("lipidomics", "lipid_canonical", "tile-lipidomics", "PROBE-lipid-reopen")
  expect_true(TRUE)
})
