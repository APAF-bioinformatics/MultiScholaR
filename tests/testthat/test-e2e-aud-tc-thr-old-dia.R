source(testthat::test_path("aud-tc-body.R"), local = TRUE)
test_that("AUD thr-old-dia", { tc_threshold_journey("prot_dia", TRUE) })
