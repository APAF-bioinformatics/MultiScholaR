source(testthat::test_path("aud-fi-body.R"), local = TRUE)
test_that("AUD lipidomics folder", { aud_journey("lipidomics", "folder") })
