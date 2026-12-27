library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD back-limpa", { aud_journey("back_limpa", load = .uxn_prot("prot_dia_limpa"), choices = list(norm = list(ruv_design = "none"), da = .aud_da_all), hand = list(list(norm = list(ruv_design = "groups_all_features")), list(norm = list(ruv_design = "none")))) })
