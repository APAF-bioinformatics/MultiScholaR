library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD back-lipid", { aud_journey("back_lipid", load = .uxn_wide("lipidomics"), choices = .aud_wide, hand = list(list(norm = list(norm_method = "none"), da = list(da_q_val_thresh = 0.2)), list(norm = list(norm_method = "quantile"), da = list(da_q_val_thresh = 0.1)))) })
