source(testthat::test_path("aud-tc-body.R"), local = TRUE)
test_that("AUD thr-old-lfq", { tc_threshold_journey("prot_lfq", TRUE) })
