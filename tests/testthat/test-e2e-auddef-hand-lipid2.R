library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD hand-lipid2", { aud_journey("hand_lipid2", load = .uxn_wide("lipidomics"), choices = .aud_wide, hand = list(list(norm = list(ruv_design = "legacy", ruv_mode = "manual", ruv_percentage = 20, ruv_k = 1), da = list(da_q_val_thresh = 0.2)))) })
