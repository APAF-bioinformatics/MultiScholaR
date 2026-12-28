library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD late-lipid", { aud_journey("late_lipid", load = .uxn_wide("lipidomics"), choices = .aud_wide, late = list(norm = list(k_penalty_weight = 0.7), da = list(da_q_val_thresh = 0.2, treat_lfc_cutoff = 0.05))) })
