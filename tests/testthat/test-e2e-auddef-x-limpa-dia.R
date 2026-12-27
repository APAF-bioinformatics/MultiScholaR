library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD x-limpa-dia", { aud_journey("x_limpa_dia", load = .uxn_prot("prot_dia_limpa"), import = .uxn_prot("prot_dia"), choices = .aud_limpa) })
