# VAL-1206 (Figure 6 results audit, section 4a): the integration record, sample table, report and manifests. Each test fails
# on the code before the change. No model, statistic or enrichment answer is touched; old records still read.

val1206Aligned <- function(batch) {
    plan <- list(kept = c("a", "b", "c"), groups = list(a = "g1", b = "g1", c = "g2"), shared = c("a", "b", "c"),
        notes = character())
    summary <- list(integrationViewSummaryRow("v", "o", 4L, 0L, 0L, 0L, 4L, 3L))
    integrationAlignedValue(NULL, plan, present = list(v = c("a", "b", "c")), runs = list(v = list(a = "r1", b = "r2", c = "r3")),
        views = "v", summary = summary, batch = batch)
}

test_that("APP-01: the declared batch sits beside the group in the aligned sample table, the saved design and the screen table", {
    batch <- c(a = "day1", b = "day2", c = "day1")
    with <- val1206Aligned(batch)
    expect_identical(names(with$samples)[1:3], c("biological_sample", "group", "batch"))
    expect_identical(with$samples$batch, c("day1", "day2", "day1"))
    expect_identical(names(val1206Aligned(NULL)$samples), c("biological_sample", "group", "views_present", "v_runs"))
    dir <- withr::local_tempdir()
    saved <- utils::read.delim(integrationSaveDesign(with$samples, dir), stringsAsFactors = FALSE)
    expect_identical(saved$batch, c("day1", "day2", "day1"))
    table <- integrationAlignmentSampleTable(list(aligned = with, views = "v"))
    expect_identical(names(table)[1:4], unname(integrationGuiTexts()[c("col_sample", "col_group", "col_batch", "col_views_present")]))
    expect_identical(table[[3L]], c("day1", "day2", "day1"))
    expect_false("Declared batch" %in% names(integrationAlignmentSampleTable(list(aligned = val1206Aligned(NULL), views = "v"))))
})

test_that("APP-02: the Methods draft and the settings rows describe the declared-batch test when it ran, and only then", {
    tested <- data.frame(factor = c("Factor1", "Factor2"), status = "tested", permutations = 720, p_floor = 1 / 720,
        adjusted_over = 2L, stringsAsFactors = FALSE)
    facts <- integrationRecordPairingFacts(list(pairing_association = tested))
    expect_identical(facts$arrangements, "720")
    expect_identical(facts$floor, "0.00139")
    expect_identical(facts$adjusted_over, 2L)
    # Not run: no table, or every factor "cannot_test", or old records without the table.
    expect_null(integrationRecordPairingFacts(list()))
    expect_null(integrationRecordPairingFacts(list(pairing_association = transform(tested, status = "cannot_test"))))
    # The same from the JSON form (a list of rows).
    rows <- jsonlite::fromJSON(jsonlite::toJSON(tested, auto_unbox = TRUE), simplifyVector = FALSE)
    expect_identical(integrationRecordPairingFacts(list(pairing_association = rows))$arrangements, "720")
    texts <- integrationRecordTexts()
    sentence <- sprintf(texts[["methods_pairing"]], facts$arrangements, facts$floor, "2 factors", "Benjamini-Hochberg")
    expect_match(sentence, "All 720 arrangements were compared, none sampled, so a p-value is never smaller than 0.00139", fixed = TRUE)
    expect_match(sentence, "adjusted across the 2 factors tested (Benjamini-Hochberg)", fixed = TRUE)
    # IR-03: the within-media share, its adjustment and the naming rule, from the fields the record carries.
    with_shares <- transform(tested, within_share_percent = c(60, 10), within_share_adjusted_percent = c(55, -3), named = c(TRUE, FALSE))
    expect_identical(integrationRecordPairingFacts(list(pairing_association = with_shares))$named, "Factor1")
    expect_identical(integrationRecordPairingFacts(list(pairing_association = transform(with_shares, named = FALSE)))$named, "none")
    expect_null(facts$named)
    # IR-10: a table cut by "Factors shown" (one row of the two tested factors, the named one absent) gives no naming clause.
    cut <- with_shares[2L, ]
    expect_null(integrationRecordPairingFacts(list(pairing_association = cut))$named)
    expect_match(sprintf(texts[["methods_pairing_shares"]], "Factor1"), "factor named: Factor1", fixed = TRUE)
    expect_match(sprintf(texts[["methods_pairing_shares"]], "Factor1"), "(batches - 1) x (groups - 1)", fixed = TRUE)
})

test_that("IR-01: a sample table saved before the batch column is compared on the columns it recorded", {
    recorded <- list(factors = data.frame(f = 1), weights = data.frame(w = 1), variance_explained = data.frame(v = 1),
        variance_total = data.frame(t = 1), view_summary = data.frame(view = "v"),
        samples = data.frame(biological_sample = c("a", "b"), group = c("g1", "g2"), views_present = 1:2, stringsAsFactors = FALSE))
    replayed <- recorded
    replayed$samples <- cbind(recorded$samples[1:2], batch = c("d1", "d2"), recorded$samples[3], stringsAsFactors = FALSE)
    out <- integrationCompareModels(recorded, replayed)
    expect_true(out$equal)
    expect_true(out$identical)
    # A real difference in a recorded column is still seen.
    replayed$samples$group[[1L]] <- "other"
    expect_false(integrationCompareModels(recorded, replayed)$equal)
})

test_that("APP-05 and APP-06: unused organism settings are not recorded; terms_in_table and the old name are both read", {
    settings <- list(correlation_method = "spearman", kegg_organism = "hsa", reactome_organism = "Homo sapiens", string_species = 93061L)
    expect_identical(names(integrationRecordEnrichmentSettings(settings, "string")), c("correlation_method", "string_species"))
    # KEGG and Reactome entries do not use STRING's species, FDR or rank direction either (IR-05).
    settings$string_fdr <- 0.05
    settings$string_rank_direction <- -1L
    expect_identical(names(integrationRecordEnrichmentSettings(settings, "kegg")), c("correlation_method", "kegg_organism"))
    expect_identical(names(integrationRecordEnrichmentSettings(settings, "reactome")), c("correlation_method", "reactome_organism"))
    expect_identical(integrationRecordTermsInTable(list(terms_in_table = 33L)), 33L)
    expect_identical(integrationRecordTermsInTable(list(tests = 12L)), 12L)
    # A record made before the rename holds the checksum as `mapping_sha256`; a new one as `mapping_columns_sha256`.
    expect_identical(integrationReferenceColumnsSha(list(mapping_sha256 = "old")), "old")
    expect_identical(integrationReferenceColumnsSha(list(mapping_columns_sha256 = "new", mapping_sha256 = "old")), "new")
})

test_that("APP-11: the 'no match' count is split into its two causes where the route recorded them, and read as one for old records", {
    texts <- integrationRecordTexts()
    old <- list(unmapped = 7L)
    new <- list(unmapped = 7L, no_partner = 5L, no_string_id = 2L)
    expect_identical(integrationReferenceNoMatchText(old, texts[["enrich_counts_no_match"]], texts[["enrich_counts_no_match_split"]]),
        "7 without a match")
    split <- integrationReferenceNoMatchText(new, texts[["enrich_counts_no_match"]], texts[["enrich_counts_no_match_split"]])
    expect_match(split, "7 without a match (5 with no partner in the reference, 2 with a partner without a STRING identifier)", fixed = TRUE)
    gui <- integrationGuiTexts()
    expect_match(integrationReferenceNoMatchText(new, gui[["enrich_reference_no_match"]], gui[["enrich_reference_no_match_split"]]),
        "5 have no partner in the reference organism; 2 have a partner that has no STRING identifier", fixed = TRUE)
    expect_true(nzchar(gui[["association_adjusted_negative"]]))
})

test_that("APP-09: one comparison id form, name=expression", {
    expect_identical(integrationInputComparisonId("Sera_vs_RPMI", "groupSera-groupRPMI"), "Sera_vs_RPMI=groupSera-groupRPMI")
    expect_identical(integrationInputComparisonId(" A ", " B-C"), "A=B-C")
})
