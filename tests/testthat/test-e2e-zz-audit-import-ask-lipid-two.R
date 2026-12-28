# Audit only.
source(testthat::test_path("zz-audit-import-ask-body.R"), local = TRUE)
test_that("audit: import question, lipid-two", .auImportAsk("lipid_canonical", "lipidomics", "pathway_enrichment/a.tab"))
