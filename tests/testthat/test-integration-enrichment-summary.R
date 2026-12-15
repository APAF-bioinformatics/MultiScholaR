# KIT-429: the enrichment summary and the record say what was found, not that features "matched" a database: STRING's
# caution and publication count, the Methods text of a STRING-only record, and the pathway table counts of KEGG and
# Reactome. Pure functions on constructed products and records; no store, no network.

sumRanking <- list(features = 12L, ranked = 12L, too_few_samples = 0L, no_variation = 0L, internal_standard = 0L)
sumDirection <- list(feature_id = "P1", view = "proteomics", sign = 1L)

sumStringValue <- function(lookup = list(sent = 737L, recognised = 615L, unrecognised = 122L, state = "recorded")) {
    list(database = "string", factor = "Factor1", view = "transcriptomics",
        service = list(version = list(string_version = "12.5"), identifiers = 737L, identifier_lookup = lookup),
        ranking_counts = sumRanking, mapping_counts = list(mapped = 737L, unmapped = 0L, duplicated = 0L),
        direction = sumDirection, tests = 42548L,
        terms = data.frame(category = c(rep("KEGG", 1132L), rep("Publications", 41416L)), stringsAsFactors = FALSE))
}

sumKeggValue <- function(in_table = TRUE) {
    counts <- list(mapped = 50L, unmapped = 3L, duplicated = 2L)
    if (in_table) counts <- c(counts, list(in_table = 41L, not_in_table = 9L))
    list(database = "kegg", factor = "Factor1", view = "metabolomics_GCMS", service = list(release = "KEGG 116.0"),
        ranking_counts = sumRanking, mapping_counts = counts, direction = sumDirection, tests = 3L)
}

test_that("KIT-429 criterion 4: the STRING summary has the caution once, the publication count and the term count once", {
    texts <- integrationGuiTexts()
    summary <- integrationEnrichmentSummary(sumStringValue(), texts)
    expect_false(any(grepl("matched", summary, ignore.case = TRUE)))
    expect_identical(sum(summary == paste(texts[["enrich_caution"]], texts[["enrich_string_caution"]])), 1L)
    expect_true(grepl("This app has not measured STRING's error rate.", paste(summary, collapse = " "), fixed = TRUE))
    expect_identical(sum(summary == "STRING returned 42,548 terms, of them 41,416 publications."), 1L)
    expect_identical(sum(grepl("42,548", summary, fixed = TRUE)), 1L)
    expect_false(any(grepl("terms or pathways in the table", summary, fixed = TRUE)))
    expect_true("Sent to STRING: 737 identifiers. STRING's name look-up has an entry for 615 of them and none for 122." %in%
        summary)
})

test_that("KIT-429 criterion 4: a pre-ranked KEGG product has no duplicate caution or count sentence and no STRING sentence", {
    texts <- integrationGuiTexts()
    summary <- integrationEnrichmentSummary(sumKeggValue(), texts)
    expect_identical(sum(summary == texts[["enrich_caution"]]), 1L)
    expect_identical(sum(grepl("terms or pathways in the table", summary, fixed = TRUE)), 1L)
    expect_false(any(grepl("STRING", summary, fixed = TRUE)))
    expect_false(any(grepl("matched", summary, ignore.case = TRUE)))
})

sumStringEntry <- function(lookup = list(sent = 10L, recognised = 7L, unrecognised = 3L, state = "recorded")) {
    list(complete = TRUE, database = "string", factor = "Factor1", view = "proteomics",
        settings = list(correlation_method = "pearson", min_samples = 5L), mapping_counts = list(mapped = 10L),
        ranking_counts = sumRanking, service = list(version = list(string_version = "12.5"), species = "9606",
            queried_at = "x", identifiers = 10L, identifier_lookup = lookup))
}

sumKeggEntry <- function(in_table = 41L) {
    list(complete = TRUE, database = "kegg", factor = "Factor1", view = "metabolomics_GCMS", omic = "metabolomics",
        settings = list(correlation_method = "pearson", min_samples = 5L), ranking_counts = sumRanking,
        mapping_counts = c(list(mapped = 50L), if (!is.null(in_table)) list(in_table = in_table)),
        service = list(release = "KEGG 116.0", organism = "hsa", min_set_size = 5L, max_set_size = 500L,
            pathways_testable = 20L, seed = 1L))
}

test_that("KIT-429 criterion 5: the Methods text has STRING's limits clause for a STRING-only record, once in a mixed one", {
    texts <- integrationRecordTexts()
    clause <- texts[["methods_enrich_limits_string"]]
    string_only <- integrationMethodsEnrichment(list(enrichment = list(sumStringEntry())), texts)
    expect_identical(sum(string_only == clause), 1L)
    mixed <- integrationMethodsEnrichment(list(enrichment = list(sumStringEntry(), sumKeggEntry(), sumStringEntry())), texts)
    expect_identical(sum(mixed == clause), 1L)
    expect_identical(sum(startsWith(mixed, texts[["methods_enrich_limits_tests"]])), 1L)
    kegg_only <- integrationMethodsEnrichment(list(enrichment = list(sumKeggEntry())), texts)
    expect_false(clause %in% kegg_only)
    expect_false(any(grepl("independent of the others", kegg_only, fixed = TRUE)))
    expect_identical(sum(startsWith(kegg_only, texts[["methods_enrich_limits_tests"]])), 1L)
    expect_length(kegg_only, 4L)
})

test_that("KIT-429: the Methods sentence and the record cell of a STRING entry have one form for each state", {
    texts <- integrationRecordTexts()
    recorded <- integrationMethodsEnrichment(list(enrichment = list(sumStringEntry())), texts)
    expect_true(any(grepl("STRING's name look-up has an entry for 7 of the 10 identifiers sent and none for 3.", recorded,
        fixed = TRUE)))
    unavailable <- integrationMethodsEnrichment(list(enrichment = list(sumStringEntry(list(sent = 10L,
        recognised = NA, unrecognised = NA, state = "unavailable")))), texts)
    expect_true(any(grepl("could not be reached, so it is not known how many of the 10 identifiers sent", unavailable,
        fixed = TRUE)))
    old <- sumStringEntry(NULL)
    expect_true(any(grepl("Not recorded: how many of the identifiers STRING has an entry for",
        integrationMethodsEnrichment(list(enrichment = list(old)), texts), fixed = TRUE)))
    expect_false(any(grepl("matched", c(recorded, unavailable), ignore.case = TRUE)))
    expect_identical(integrationRecordCountsText(sumStringEntry(), texts),
        "12 measured, 12 ranked, 10 with an identifier in the right form, STRING's name look-up has an entry for 7 and none for 3")
    expect_match(integrationRecordCountsText(old, texts), "STRING's name look-up: not recorded", fixed = TRUE)
    expect_match(integrationRecordCountsText(sumStringEntry(list(sent = 10L, recognised = NA, unrecognised = NA,
        state = "unavailable")), texts), "could not be reached", fixed = TRUE)
})

test_that("KIT-429 criterion 6: an identifier of valid form absent from the downloaded table is not counted as found", {
    kegg <- data.frame(pathway = c("path:hsa00010", "path:hsa00010", "path:mmu00010"),
        compound = c("cpd:C00001", "cpd:C00002", "cpd:C00003"), stringsAsFactors = FALSE)
    found <- integrationEnrichmentTableIdentifiers(list(database = "kegg", kegg_organism = "hsa"), kegg)
    expect_setequal(found, c("C00001", "C00002"))
    ranked <- c("C00001", "C00003", "C99999")
    expect_identical(sum(ranked %in% found), 1L)
    reactome <- data.frame(chebi_id = c("15377", "16236"), reactome_id = c("R-HSA-1", "R-HSA-2"),
        reactome_term = c("a", "b"), organism = c("Homo sapiens", "Mus musculus"), stringsAsFactors = FALSE)
    expect_identical(integrationEnrichmentTableIdentifiers(list(database = "reactome", reactome_organism = "Homo sapiens"),
        reactome), "CHEBI:15377")
})

test_that("KIT-429 criterion 6: the tab and the record say the same found count; an older entry says not recorded, never NA", {
    texts <- integrationGuiTexts()
    record_texts <- integrationRecordTexts()
    summary <- integrationEnrichmentSummary(sumKeggValue(), texts)
    expect_true(sprintf(texts[["enrich_in_table"]], "KEGG", 41L, 50L, 9L) %in% summary)
    expect_true(any(grepl("Identifiers in the right form for the database: 50; not in the right form: 3", summary,
        fixed = TRUE)))
    expect_identical(integrationRecordCountsText(sumKeggEntry(), record_texts),
        "12 measured, 12 ranked, 50 with an identifier in the right form, 41 found in the pathway table")
    old_summary <- integrationEnrichmentSummary(sumKeggValue(in_table = FALSE), texts)
    expect_true(texts[["enrich_in_table_not_recorded"]] %in% old_summary)
    expect_false(any(grepl("\\bNA\\b", old_summary)))
    old_cell <- integrationRecordCountsText(sumKeggEntry(in_table = NULL), record_texts)
    expect_match(old_cell, "found in the pathway table: not recorded", fixed = TRUE)
    expect_false(grepl("\\bNA\\b", old_cell))
})

test_that("KIT-429 criterion 6: the refusals, the record header and the Methods settings no longer say matched", {
    refusals <- INTEGRATION_ENRICHMENT_REFUSALS[c("integration_enrichment_too_few_mapped",
        "integration_enrichment_no_overlap", "integration_enrichment_too_few_complete")]
    expect_false(any(grepl("matched", refusals, ignore.case = TRUE)))
    texts <- integrationRecordTexts()
    expect_false(grepl("matched", texts[["col_enrich_features"]], fixed = TRUE))
    expect_false(grepl("matched", texts[["enrich_counts_value"]], fixed = TRUE))
    settings <- texts[paste0("methods_test_settings_", c("camera_floor", "permutation", "camera", "camera_pr"))]
    expect_false(any(grepl("matched", settings, fixed = TRUE)))
    expect_true(all(grepl("identifiers in the right form;", settings, fixed = TRUE)))
    expect_false(grepl("matched", integrationGuiTexts()[["enrich_mapping"]], fixed = TRUE))
})
