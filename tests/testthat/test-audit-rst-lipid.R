library(testthat)
source(testthat::test_path("audit-reset-body.R"), local = TRUE)
test_that("RST lipid", { skip_if_no_e2e_browser(); a <- .lane_app("lipid_canonical", "lipidomics", "r"); withr::defer(e2e_stop_driver(a$driver)); g <- .given("lipid_canonical"); .resets(a, g, unique(g$group)[1:2]); expect_true(TRUE) })
