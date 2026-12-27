library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD legacy-lipid", { aud_journey("legacy_lipid", load = .uxn_wide("lipidomics"), choices = list(norm = list(ruv_design = "legacy", ruv_mode = "manual", ruv_percentage = 20, ruv_k = 1), da = .aud_da_all)) })
