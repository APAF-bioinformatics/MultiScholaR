# Audit only.
source(testthat::test_path("zz-audit-open-body.R"), local = TRUE)
test_that("audit: already open, transcriptomics", .auOpen("transcriptomics"))
