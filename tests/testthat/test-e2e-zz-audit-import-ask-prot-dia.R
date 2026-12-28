# Audit only.
source(testthat::test_path("zz-audit-import-ask-body.R"), local = TRUE)
test_that("audit: import question, prot-dia", .auImportAsk("prot_dia", "proteomics", "protein_qc/qc.png", "DIA"))
