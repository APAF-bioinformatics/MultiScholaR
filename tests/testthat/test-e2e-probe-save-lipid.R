library(testthat)
test_that("PROBE lipidomics save after a changed-design folder import", {
  skip_if_no_e2e_browser()
  PROBE_CASE <<- "lipid-save"
  probeSaveJourney("lipidomics", "lipid_canonical", "tile-lipidomics", "PROBE-lipid-save")
  expect_true(TRUE)
})
