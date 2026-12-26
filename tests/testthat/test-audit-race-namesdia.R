library(testthat)
source(testthat::test_path("audit-race-body.R"), local = TRUE)
test_that("RACE namesdia", { .lane("prot_dia","proteomics","names"); expect_true(TRUE) })
