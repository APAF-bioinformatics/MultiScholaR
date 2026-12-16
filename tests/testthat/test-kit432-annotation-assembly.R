# KIT-432 Part 2, test 10: the assembly of the annotation table and the mapping table from a gene-to-GO table (as the
# S-uniprot parser outputs it). The kernel is not changed: it is passed all tested genes and restricts them to the genes
# the term table holds, so the test asserts the returned result's `@universe` (as test-kit205-enrichment-background.R
# does) and the kernel's own count `enrichmentGoTestable(...)$universe`. Real GO ids; no service is called.

k432AssemblySkip <- function() {
    testthat::skip_if_not_installed("GO.db")
    testthat::skip_if_not_installed("AnnotationDbi")
}

# gA: two terms (BP immune response, MF protein binding); gB: BP immune response and CC nucleus; gO: only an obsolete id
# (GO:0000002); gP: only the biological process root (GO:0008150), removed by the kernel; gX: not in the table.
k432GeneGo <- function() {
    data.frame(Entry = c("gA", "gB", "gO", "gP"),
        go_id = c("GO:0006955; GO:0005515", "GO:0006955; GO:0005634", "GO:0000002", "GO:0008150"),
        Reviewed = c("reviewed", "unreviewed", "reviewed", "reviewed"), stringsAsFactors = FALSE)
}

k432Tested <- c("gA", "gB", "gO", "gP", "gX")

test_that("KIT-432 T10: the gene sets equal the declared pairs and the counts are exact", {
    k432AssemblySkip()
    res <- trxEnrichmentAnnotationTable(k432GeneGo(), k432Tested)
    direct <- suppressWarnings(buildUniprotGoGeneSets(res$annotations, "none")$term2gene)
    pairs <- paste(as.character(direct$TERM), as.character(direct$Entry))
    expect_identical(sort(pairs, method = "radix"), sort(c("GO:0005515 gA", "GO:0006955 gA", "GO:0005634 gB",
        "GO:0006955 gB", "GO:0008150 gP"), method = "radix"))
    expect_identical(res$counts$tested, 5L)
    expect_identical(res$counts$annotated, 2L)
    expect_identical(res$counts$unannotated, 3L)
    expect_identical(res$counts$universe, 2L)
    lost <- res$go_ids_not_in_go_db
    expect_identical(c(lost$obsolete, lost$secondary, lost$unknown, lost$total), c(1L, 0L, 0L, 1L))
})

test_that("KIT-432 T10: the mapping table lists every tested gene, sorted, and its SHA-256 ignores the input order", {
    k432AssemblySkip()
    res <- trxEnrichmentAnnotationTable(k432GeneGo(), k432Tested)
    expect_identical(res$mapping$gene, c("gA", "gB", "gO", "gP", "gX"))
    expect_identical(res$mapping$annotated, c("yes", "yes", "no", "no", "no"))
    expect_identical(res$mapping$go_count, c(2L, 2L, 0L, 1L, 0L))
    expect_identical(res$mapping$status, c("matched", "matched", "matched", "matched", "unmatched"))
    expect_match(res$mapping_sha256, "^[0-9a-f]{64}$")
    shuffled <- trxEnrichmentAnnotationTable(k432GeneGo()[c(4L, 2L, 1L, 3L), ], rev(k432Tested))
    expect_identical(shuffled$mapping_sha256, res$mapping_sha256)
    changed <- k432GeneGo()
    changed$go_id[[3L]] <- "GO:0005515"
    expect_false(identical(trxEnrichmentAnnotationTable(changed, k432Tested)$mapping_sha256, res$mapping_sha256))
})

test_that("KIT-432 T10: the kernel's result universe is the annotated tested genes only", {
    k432AssemblySkip()
    testthat::skip_if_not_installed("clusterProfiler")
    res <- trxEnrichmentAnnotationTable(k432GeneGo(), k432Tested)
    enrich <- clusterProfiler::enricher(gene = "gA", universe = k432Tested, TERM2GENE = res$sets$term2gene,
        TERM2NAME = res$sets$term2name, pvalueCutoff = 1, qvalueCutoff = 1, minGSSize = 1, maxGSSize = 500,
        pAdjustMethod = "BH")
    expect_false(is.null(enrich))
    annotated_tested <- c("gA", "gB")
    expect_identical(sort(enrich@universe, method = "radix"), annotated_tested)
    expect_identical(length(enrich@universe), res$counts$annotated)
    expect_identical(enrichmentGoTestable(res$sets$term2gene, k432Tested)$universe, length(annotated_tested))
    # the obsolete-only, root-only and absent genes are not in the universe
    expect_false(any(c("gO", "gP", "gX") %in% enrich@universe))
})

test_that("KIT-432 T10 (mutation check): an assembly that gives an unannotated gene a placeholder row fails the universe assertion", {
    k432AssemblySkip()
    mutated_input <- rbind(k432GeneGo(), data.frame(Entry = "gX", go_id = "GO:0005515", Reviewed = "reviewed",
        stringsAsFactors = FALSE))
    mutated <- trxEnrichmentAnnotationTable(mutated_input, k432Tested)
    # the assertions of the test above, applied to the mutant, fail: gX would enter the universe
    expect_false(identical(mutated$counts$annotated, 2L))
    expect_identical(mutated$counts$annotated, 3L)
    expect_identical(enrichmentGoTestable(mutated$sets$term2gene, k432Tested)$universe, 3L)
})

test_that("KIT-432 T10: a table with one aspect assembles without error and leaves the other aspects NA", {
    k432AssemblySkip()
    one <- data.frame(Entry = c("gA", "gB"), go_id = c("GO:0006955", "GO:0006954"), stringsAsFactors = FALSE)
    res <- trxEnrichmentAnnotationTable(one, c("gA", "gB", "gC"))
    expect_identical(res$counts$annotated, 2L)
    expect_identical(res$counts$unannotated, 1L)
    expect_true(all(is.na(res$annotations$go_id_go_molecular_function)))
    expect_true(all(is.na(res$annotations$go_id_go_cellular_compartment)))
    expect_false(any(is.na(res$annotations$go_id_go_biological_process)))
    expect_identical(res$mapping$annotated, c("yes", "yes", "no"))
    expect_false("Reviewed" %in% names(res$annotations))
})

test_that("KIT-432 T10: the Reviewed column is kept for the kernel's unreviewed count, and a table with no usable term assembles empty", {
    k432AssemblySkip()
    res <- trxEnrichmentAnnotationTable(k432GeneGo(), k432Tested)
    expect_identical(res$annotations$Reviewed[res$annotations$Entry == "gB"], "unreviewed")
    expect_identical(res$annotations$Reviewed[res$annotations$Entry == "gA"], "reviewed")
    empty <- trxEnrichmentAnnotationTable(data.frame(Entry = "gO", go_id = "GO:0000002", stringsAsFactors = FALSE),
        c("gO", "gX"))
    expect_null(empty$sets)
    expect_identical(empty$counts$annotated, 0L)
    expect_identical(empty$counts$unannotated, 2L)
    expect_identical(empty$mapping$annotated, c("no", "no"))
})

test_that("KIT-432 T10 (Q432-08, Q432-09): the mapping table carries entries and kept_gene, and the assembly counts the unannotated", {
    k432AssemblySkip()
    status <- data.frame(gene = c("gA", "gB", "gO", "gP", "gX"),
        status = c("matched", "matched", "matched", "reduced", "ambiguous"), kept_gene = c(NA, NA, NA, "gA", NA),
        entries = c(2L, 1L, 1L, 1L, 2L), stringsAsFactors = FALSE)
    res <- trxEnrichmentAnnotationTable(k432GeneGo()[1:3, ], k432Tested, status)
    expect_identical(names(res$mapping), c("gene", "status", "entries", "kept_gene", "annotated", "go_count"))
    expect_identical(res$mapping$entries, c(2L, 1L, 1L, 1L, 2L))
    expect_identical(res$mapping$kept_gene, c(NA, NA, NA, "gA", NA))
    expect_identical(res$mapping$status, c("matched", "matched", "matched", "reduced", "ambiguous"))
    # the counts keep their own names: no count is called "unmatched" here, the matching step owns that word
    expect_false("unmatched" %in% names(res$counts))
    expect_identical(res$counts$unannotated, 3L)
    # without a status table (a user table) the two columns are NA, and the hash reads them
    plain <- trxEnrichmentAnnotationTable(k432GeneGo(), k432Tested)
    expect_identical(names(plain$mapping), names(res$mapping))
    expect_true(all(is.na(plain$mapping$entries)))
    expect_true(all(is.na(plain$mapping$kept_gene)))
    expect_false(identical(plain$mapping_sha256, trxEnrichmentAnnotationTable(k432GeneGo(), k432Tested,
        status)$mapping_sha256))
})
