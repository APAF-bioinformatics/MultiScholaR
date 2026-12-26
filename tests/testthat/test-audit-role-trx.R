library(testthat)
source(testthat::test_path("audit-role-body.R"), local = TRUE)
test_that("ROLE trx", { skip_if_no_e2e_browser(); a <- .lane_app("trx_screen", "transcriptomics", "r"); withr::defer(e2e_stop_driver(a$driver)); g <- .given("trx_screen"); .role_run(a, g, unique(g$group)[1:2]); expect_true(TRUE) })
