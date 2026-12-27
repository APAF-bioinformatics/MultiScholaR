library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD stay-rna", { aud_journey("stay_rna", load = .uxn_rna(), choices = .aud_rna, import_again = FALSE) })
