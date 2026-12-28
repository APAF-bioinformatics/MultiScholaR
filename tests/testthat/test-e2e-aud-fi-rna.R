source(testthat::test_path("aud-fi-body.R"), local = TRUE)
test_that("AUD rna import", { aud_journey("rna", "import") })
