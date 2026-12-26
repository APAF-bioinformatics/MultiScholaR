library(testthat)
source(testthat::test_path("audit-role-body.R"), local = TRUE)
test_that("ROLE metab", { skip_if_no_e2e_browser(); a <- .lane_app("metab_lc", "metabolomics", "r"); withr::defer(e2e_stop_driver(a$driver)); g <- .given("metab_lc"); .role_run(a, g, unique(g$group)[1:2]); expect_true(TRUE) })
