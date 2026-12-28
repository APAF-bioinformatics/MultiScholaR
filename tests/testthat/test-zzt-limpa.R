source(testthat::test_path("zzt.R"), local = TRUE)
test_that("probe: enrichment without saved comparisons, limpa", ztJourney("prot_dia_limpa", "limpa"))
