library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD hand-dia", { aud_journey("hand_dia", load = .uxn_prot("prot_dia"), choices = .aud_classic, hand = list(list(norm = list(ruv_design = "legacy", norm_method = "none", min_pearson_correlation_threshold = 0.2), da = list(da_q_val_thresh = 0.2, treat_lfc_cutoff = 0.2)), list(norm = list(ruv_design = "first_pass_nulls")))) })
