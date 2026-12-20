# The text a scientist reads in the integration record, its workbook sheets and the methods paragraph carries no internal
# ticket or ledger identifiers (audit K445P-17).
test_that("the parameter tables' basis column and the record's texts name no ticket or ledger id", {
    ids <- "\\b(KIT|VAL|INT|REC|LIM)-[0-9]+"
    tables <- list(integrationMofaParameterTable()$settled_by, integrationResultsParameterTable()$settled_by,
        vapply(integrationEnrichmentParameterSpec(), function(entry) entry$settled_by, character(1)))
    for (column in tables) expect_false(any(grepl(ids, column)))
    expect_false(any(grepl(ids, INTEGRATION_ENRICHMENT_TEST_EVIDENCE$source)))
    texts <- integrationRecordTexts()
    expect_false(any(grepl(ids, unlist(texts))))
    expect_identical(texts[["col_settled_by"]], "Basis for the default")
})
