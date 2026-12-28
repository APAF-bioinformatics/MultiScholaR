source(testthat::test_path("aud-fi-body.R"), local = TRUE)
test_that("AUD metabolomics import", { aud_journey("metabolomics", "import") })
