source(testthat::test_path("aud-fi-body.R"), local = TRUE)
test_that("AUD prot_tmt folder", { aud_journey("prot_tmt", "folder") })
