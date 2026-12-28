library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD route-limpa-limpa", { aud_refused("route_limpa_limpa", .uxn_prot("prot_dia_limpa"), route = "DIA_LIMPA", choices = .aud_limpa) })
