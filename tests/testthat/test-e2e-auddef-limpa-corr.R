library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD limpa-corr", { aud_journey("limpa_corr", load = .uxn_prot("prot_dia_limpa"), choices = list(norm = list(ruv_design = "legacy_correction", min_pearson_correlation_threshold = 0.3), da = .aud_da_all)) })
