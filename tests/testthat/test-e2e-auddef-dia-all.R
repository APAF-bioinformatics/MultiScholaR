library(testthat)
source(testthat::test_path("audit-defaults-body.R"), local = TRUE)
test_that("AUD dia-all", { aud_journey("dia_all", load = .uxn_prot("prot_dia"), choices = .aud_classic) })
