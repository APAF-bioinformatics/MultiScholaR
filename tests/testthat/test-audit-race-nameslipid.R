library(testthat)
source(testthat::test_path("audit-race-body.R"), local = TRUE)
test_that("RACE nameslipid", { .lane("lipid_canonical","lipidomics","names"); expect_true(TRUE) })
