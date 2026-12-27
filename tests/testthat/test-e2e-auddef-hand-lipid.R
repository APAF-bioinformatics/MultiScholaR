library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD hand-lipid", { aud_journey("hand_lipid", load = .uxn_wide("lipidomics"), choices = .aud_wide, hand = list(list(norm = list(ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be", itsd_aggregation = "sum", norm_method = "none"), da = list(da_q_val_thresh = 0.2, treat_lfc_cutoff = 0.2)))) })
