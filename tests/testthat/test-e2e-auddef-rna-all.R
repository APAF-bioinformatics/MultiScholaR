library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD rna-all", { aud_journey("rna_all", load = .uxn_rna(), choices = .aud_rna) })
