library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD lfq-all", { aud_journey("lfq_all", load = .uxn_prot("prot_lfq"), choices = .aud_classic) })
