library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD late-limpa", { aud_journey("late_limpa", load = .uxn_prot("prot_dia_limpa"), choices = .aud_limpa, late = list(norm = list(ruv_design = "none"), da = list(da_q_val_thresh = 0.2))) })
