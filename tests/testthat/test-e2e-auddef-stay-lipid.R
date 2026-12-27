library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD stay-lipid", { aud_journey("stay_lipid", load = .uxn_wide("lipidomics"), choices = .aud_wide, import_again = FALSE) })
