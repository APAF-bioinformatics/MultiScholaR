library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD x-tmt-tmtb", { aud_journey("x_tmt_tmtb", load = .uxn_prot("prot_tmt"), import = .uxn_prot("prot_tmt", batch = TRUE), choices = .aud_classic) })
