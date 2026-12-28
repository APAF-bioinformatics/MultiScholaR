source(testthat::test_path("aud-fi-body.R"), local = TRUE)
test_that("AUD prot_dia_limpa import", { aud_journey("prot_dia_limpa", "import") })
