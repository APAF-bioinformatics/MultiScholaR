library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD badfasta-dia", { aud_refused("badfasta_dia", .uxn_prot("prot_dia"), mode = "badfasta", choices = .aud_classic) })
