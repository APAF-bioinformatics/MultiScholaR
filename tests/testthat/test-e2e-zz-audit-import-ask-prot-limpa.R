# Audit only.
source(testthat::test_path("zz-audit-import-ask-body.R"), local = TRUE)
test_that("audit: import question, prot-limpa", .auImportAsk("prot_dia_limpa", "proteomics", "pathway_enrichment/e.tsv", "DIA_LIMPA"))
