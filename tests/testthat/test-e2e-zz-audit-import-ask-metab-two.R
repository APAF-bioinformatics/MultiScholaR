# Audit only.
source(testthat::test_path("zz-audit-import-ask-body.R"), local = TRUE)
test_that("audit: import question, metab-two", .auImportAsk("metab_lc", "metabolomics", "metabolite_qc/a.png"))
