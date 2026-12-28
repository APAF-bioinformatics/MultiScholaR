source(testthat::test_path("aud-tc-body.R"), local = TRUE)
test_that("AUD thr-old-limpa", { tc_threshold_journey("prot_dia_limpa", TRUE) })
