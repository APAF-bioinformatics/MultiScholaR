library(testthat)
source(testthat::test_path("prot-load-report-body.R"))
test_that("E2E-PLR prot_lfq: a loaded session gives the report of the run", { plr_journey("prot_lfq") })
