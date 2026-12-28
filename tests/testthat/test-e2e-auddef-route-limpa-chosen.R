library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD route-limpa-chosen", { aud_refused("route_limpa_chosen", .uxn_prot("prot_dia_limpa"), .uxn_prot("prot_dia"), route = "DIA", choices = .aud_limpa, clicks_before = "DIA_LIMPA") })
