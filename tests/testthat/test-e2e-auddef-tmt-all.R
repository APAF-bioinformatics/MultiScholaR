library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD tmt-all", { aud_journey("tmt_all", load = .uxn_prot("prot_tmt"), choices = .aud_classic) })
