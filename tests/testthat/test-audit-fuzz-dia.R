library(testthat)
source(testthat::test_path("audit-reset-body.R"), local = TRUE)
test_that("RST dia", { skip_if_no_e2e_browser(); .fuzz("prot_dia", "proteomics"); expect_true(TRUE) })
