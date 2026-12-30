library(testthat)
test_that("PROBE proteomics save after a changed-design folder import", {
  skip_if_no_e2e_browser()
  PROBE_CASE <<- "prot-save"
  probeSaveJourney("proteomics", "prot_lfq", "tile-proteomics", "PROBE-prot-save")
  expect_true(TRUE)
})
