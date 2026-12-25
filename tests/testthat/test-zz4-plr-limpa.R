library(testthat)
source(testthat::test_path("prot-load-report-body.R"))
test_that("E2E-PLR prot_dia_limpa: a loaded session gives the report of the run", { plr_journey("prot_dia_limpa") })
