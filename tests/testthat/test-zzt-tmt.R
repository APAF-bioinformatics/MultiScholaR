source(testthat::test_path("zzt.R"), local = TRUE)
test_that("probe: enrichment without saved comparisons, tmt", ztJourney("prot_tmt", "tmt"))
