# Audit only.
source(testthat::test_path("zz-audit-import-ask-body.R"), local = TRUE)
test_that("audit: import question, prot-tmt", .auImportAsk("prot_tmt", "proteomics", "peptide_qc/a.png"))
