library(testthat)
source(testthat::test_path("audit-race-body.R"), local = TRUE)
test_that("RACE lipid", { .lane("lipid_canonical","lipidomics") })
