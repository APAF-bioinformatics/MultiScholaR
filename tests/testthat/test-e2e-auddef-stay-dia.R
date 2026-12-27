library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD stay-dia", { aud_journey("stay_dia", load = .uxn_prot("prot_dia"), choices = .aud_classic, import_again = FALSE) })
