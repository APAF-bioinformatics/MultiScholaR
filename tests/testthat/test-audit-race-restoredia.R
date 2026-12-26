library(testthat)
source(testthat::test_path("audit-race-body.R"), local = TRUE)
test_that("RACE restoredia", { .lane("prot_dia","proteomics",TRUE) })
