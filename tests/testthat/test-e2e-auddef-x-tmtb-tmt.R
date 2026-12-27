library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD x-tmtb-tmt", { aud_journey("x_tmtb_tmt", load = .uxn_prot("prot_tmt", batch = TRUE), import = .uxn_prot("prot_tmt"), choices = .aud_classic) })
