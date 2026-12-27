library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD metab-all", { aud_journey("metab_all", load = .uxn_wide("metabolomics"), choices = .aud_wide) })
