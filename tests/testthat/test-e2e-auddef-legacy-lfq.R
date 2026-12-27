library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD legacy-lfq", { aud_journey("legacy_lfq", load = .uxn_prot("prot_lfq"), choices = list(norm = list(ruv_design = "legacy", ruv_mode = "manual", ruv_percentage = 20, ruv_k = 1), da = .aud_da_all)) })
