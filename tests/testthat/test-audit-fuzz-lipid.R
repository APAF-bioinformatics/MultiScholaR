library(testthat)
source(testthat::test_path("audit-reset-body.R"), local = TRUE)
test_that("RST lipid", { skip_if_no_e2e_browser(); .fuzz("lipid_canonical", "lipidomics"); expect_true(TRUE) })
