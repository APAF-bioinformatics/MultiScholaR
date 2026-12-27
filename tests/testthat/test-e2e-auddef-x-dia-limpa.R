library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD x-dia-limpa", { aud_journey("x_dia_limpa", load = .uxn_prot("prot_dia"), import = .uxn_prot("prot_dia_limpa"), choices = .aud_classic) })
