source(testthat::test_path("aud-tc-body.R"), local = TRUE)
test_that("AUD count-lfq", { tc_count_journey("prot_lfq") })
