source(testthat::test_path("zzt.R"), local = TRUE)
test_that("probe: enrichment without saved comparisons, lfq", ztJourney("prot_lfq", "lfq"))
