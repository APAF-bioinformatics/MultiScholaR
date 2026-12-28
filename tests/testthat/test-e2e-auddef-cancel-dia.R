library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD cancel-dia", { aud_refused("cancel_dia", .uxn_prot("prot_dia"), mode = "cancel", choices = .aud_classic) })
