library(testthat)
source(testthat::test_path("audit-role-body.R"), local = TRUE)
test_that("ROLE lipid", { skip_if_no_e2e_browser(); a <- .lane_app("lipid_canonical", "lipidomics", "r"); withr::defer(e2e_stop_driver(a$driver)); g <- .given("lipid_canonical"); .role_run(a, g, unique(g$group)[1:2]); expect_true(TRUE) })
