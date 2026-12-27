library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD limpa-none", { aud_journey("limpa_none", load = .uxn_prot("prot_dia_limpa"), choices = list(norm = .aud_norm_all("none", rule = FALSE), da = .aud_da_all)) })
