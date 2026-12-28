source(testthat::test_path("aud-fi-body.R"), local = TRUE)
test_that("AUD prot_dia import", { aud_journey("prot_dia", "import") })
