library(testthat)
source(testthat::test_path("audit-race-body.R"), local = TRUE)
test_that("RACE lfq", { .lane("prot_lfq","proteomics") })
