library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD route-limpa-dia", { aud_refused("route_limpa_dia", .uxn_prot("prot_dia_limpa"), .uxn_prot("prot_dia"), route = "DIA", choices = .aud_limpa) })
