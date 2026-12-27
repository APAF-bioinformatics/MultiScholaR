library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD limpa-all", { aud_journey("limpa_all", load = .uxn_prot("prot_dia_limpa"), choices = .aud_limpa) })
