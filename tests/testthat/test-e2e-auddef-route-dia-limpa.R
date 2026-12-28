library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD route-dia-limpa", { aud_refused("route_dia_limpa", .uxn_prot("prot_dia"), .uxn_prot("prot_dia_limpa"), route = "DIA_LIMPA", choices = .aud_classic) })
