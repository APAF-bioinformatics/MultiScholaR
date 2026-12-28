source(testthat::test_path("aud-tc-body.R"), local = TRUE)
test_that("AUD thr-old-lipid", { tc_threshold_journey("lipidomics", TRUE) })
