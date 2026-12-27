library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD lipid-all", { aud_journey("lipid_all", load = .uxn_wide("lipidomics"), choices = .aud_wide) })
