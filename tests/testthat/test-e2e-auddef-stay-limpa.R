library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD stay-limpa", { aud_journey("stay_limpa", load = .uxn_prot("prot_dia_limpa"), choices = .aud_limpa, import_again = FALSE) })
