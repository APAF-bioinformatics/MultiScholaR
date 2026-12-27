library(testthat)
source(testthat::test_path("uxh-report-body.R"), local = TRUE)
test_that("UXB1 prot_dia_limpa: a session loaded into an empty project gives its report and copies, twice", { plr_journey("prot_dia_limpa") })
