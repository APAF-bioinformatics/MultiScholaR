source(testthat::test_path("aud-fi-body.R"), local = TRUE)
test_that("AUD prot_lfq import", { aud_journey("prot_lfq", "import") })
