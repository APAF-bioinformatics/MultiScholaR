library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD quick-lipid", { aud_journey("quick_lipid", load = .uxn_wide("lipidomics"), choices = .aud_wide, quick = list(norm = list(norm_method = "none"), da = list(da_q_val_thresh = 0.2))) })
