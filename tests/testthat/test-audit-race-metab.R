library(testthat)
source(testthat::test_path("audit-race-body.R"), local = TRUE)
test_that("RACE metab", { .lane("metab_lc","metabolomics") })
