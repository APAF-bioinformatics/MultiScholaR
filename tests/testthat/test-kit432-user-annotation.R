# KIT-432 Part 2, test 15: the S-user reader (the user-supplied annotation table, shared by the proteomics and the
# transcriptomics Enrichment tabs) and the canonical, row-order-independent hash of its pair table. Pure functions on
# small files written here; no service is called. The counts are derived by hand in the comments.

k432WriteLines <- function(lines, ext = ".csv") {
    path <- tempfile("k432-annotation-", fileext = ext)
    writeLines(lines, path)
    path
}

k432SkipUnlessGoDb <- function() {
    testthat::skip_if_not_installed("GO.db")
    testthat::skip_if_not_installed("AnnotationDbi")
}

# 13 lines after the header; the last (",,") is an Excel-style blank row, so 12 rows are read.
k432MainLines <- c(
    "gene,GO_terms,note",
    "g1,GO:0006955,x",
    "g2,\"GO:0006955; GO:0005515\",x",
    "g3,GO:0006955|GO:0003674,x",
    "g4,go:0005515,x",
    "g5,,x",
    "g6,GO:12,x",
    "g7,GO:0006955 GO:0005515,x",
    "g1,GO:0006955,x",
    ",GO:0006955,x",
    "g8,GO:0000002,x",
    "g9,GO:0000021,x",
    "g10,GO:9999999,x",
    ",,")

test_that("KIT-432 T15: the reader counts rows, pairs, drops and ids exactly and returns the canonical sorted pairs", {
    k432SkipUnlessGoDb()
    res <- readEnrichmentUserAnnotation(k432WriteLines(k432MainLines))
    expect_identical(res$columns[["id"]], "gene")
    expect_identical(res$columns[["go"]], "GO_terms")
    counts <- res$counts
    expect_identical(counts$rows_read, 12L)
    expect_identical(counts$pairs_read, 12L)
    expect_identical(counts$valid_pairs, 11L)
    expect_identical(counts$duplicate_pairs, 1L)
    expect_identical(counts$dropped_empty, 1L)
    expect_identical(counts$dropped_malformed, 1L)
    expect_identical(counts$dropped_no_id, 1L)
    expect_identical(counts$dropped, 3L)
    expect_identical(counts$distinct_ids, 8L)
    expect_identical(counts$distinct_go_ids, 6L)
    expected <- data.frame(
        Entry = c("g1", "g10", "g2", "g2", "g3", "g3", "g4", "g7", "g7", "g8", "g9"),
        go_id = c("GO:0006955", "GO:9999999", "GO:0005515", "GO:0006955", "GO:0003674", "GO:0006955", "GO:0005515",
            "GO:0005515", "GO:0006955", "GO:0000002", "GO:0000021"), stringsAsFactors = FALSE)
    expect_identical(res$pairs, expected)
    # GO ids GO.db does not hold, by class: obsolete GO:0000002, secondary GO:0000021, unknown GO:9999999.
    lost <- res$go_ids_not_in_go_db
    expect_identical(c(lost$obsolete, lost$secondary, lost$unknown, lost$total), c(1L, 1L, 1L, 3L))
})

test_that("KIT-432 T15: the annotation table is in the shape the kernel reads, with NA for an absent aspect", {
    k432SkipUnlessGoDb()
    res <- readEnrichmentUserAnnotation(k432WriteLines(k432MainLines))
    annotation <- res$annotations
    expect_identical(annotation$Entry, c("g1", "g10", "g2", "g3", "g4", "g7", "g8", "g9"))
    aspect_columns <- c("go_id_go_biological_process", "go_id_go_molecular_function", "go_id_go_cellular_compartment")
    expect_true(all(aspect_columns %in% names(annotation)))
    pick <- function(gene, column) annotation[[column]][annotation$Entry == gene]
    expect_identical(pick("g1", "go_id_go_biological_process"), "GO:0006955")
    expect_true(is.na(pick("g1", "go_id_go_molecular_function")))
    expect_identical(pick("g2", "go_id_go_molecular_function"), "GO:0005515")
    expect_identical(pick("g3", "go_id_go_molecular_function"), "GO:0003674")
    # An entry whose only GO id GO.db does not hold is kept with NA in every aspect (it is unannotated).
    expect_true(all(is.na(unlist(annotation[annotation$Entry == "g8", aspect_columns]))))
})

test_that("KIT-432 T15: a table with one aspect gives NA aspect columns and does not error in the kernel's builder", {
    k432SkipUnlessGoDb()
    path <- k432WriteLines(c("gene,GO", "a,GO:0006955; GO:0006954", "b,GO:0006954"))
    res <- readEnrichmentUserAnnotation(path)
    annotation <- res$annotations
    expect_identical(annotation$go_id_go_biological_process, c("GO:0006954; GO:0006955", "GO:0006954"))
    expect_true(all(is.na(annotation$go_id_go_molecular_function)))
    expect_true(all(is.na(annotation$go_id_go_cellular_compartment)))
    sets <- buildUniprotGoGeneSets(annotation, goPropagationShipped)
    expect_gt(nrow(sets$term2gene), 0L)
    expect_true(all(c("a", "b") %in% sets$term2gene$Entry))
})

test_that("KIT-432 T15: a tab-delimited file and a chosen header give the same pairs as the comma file", {
    k432SkipUnlessGoDb()
    comma <- readEnrichmentUserAnnotation(k432WriteLines(c("id,GO", "a,GO:0006955", "b,GO:0005515")))
    tab <- readEnrichmentUserAnnotation(k432WriteLines(c("id\tGO", "a\tGO:0006955", "b\tGO:0005515"), ".tsv"))
    expect_identical(tab$pairs, comma$pairs)
    expect_identical(tab$sha256, comma$sha256)
    chosen <- readEnrichmentUserAnnotation(k432WriteLines(c("go_notes,gene_id,GO_ids", "z,a,GO:0006955", "z,b,GO:0005515")),
        id_column = "gene_id", go_column = "GO_ids")
    expect_identical(chosen$pairs, comma$pairs)
    expect_identical(chosen$columns[["id"]], "gene_id")
})

test_that("KIT-432 T15: the SHA-256 of the canonical table ignores row order and duplicate rows and sees one changed pair", {
    k432SkipUnlessGoDb()
    sha <- function(lines) readEnrichmentUserAnnotation(k432WriteLines(lines))$sha256
    base <- sha(c("id,GO", "a,GO:0006955", "b,GO:0005515", "b,GO:0006955"))
    expect_match(base, "^[0-9a-f]{64}$")
    expect_identical(sha(c("id,GO", "b,GO:0006955", "a,GO:0006955", "b,GO:0005515")), base)
    expect_identical(sha(c("id,GO", "a,GO:0006955", "b,GO:0005515", "b,GO:0006955", "a,GO:0006955")), base)
    expect_identical(sha(c("id,GO", "a,GO:0006955", "b,\"GO:0006955;GO:0005515\"")), base)
    expect_false(identical(sha(c("id,GO", "a,GO:0006954", "b,GO:0005515", "b,GO:0006955")), base))
    expect_false(identical(sha(c("id,GO", "a,GO:0006955", "b,GO:0005515")), base))
})

test_that("KIT-432 T15: refusals are classed conditions with the DRAFT sentences", {
    k432SkipUnlessGoDb()
    texts <- enrichmentUserAnnotationTexts()
    refusal <- function(lines, ..., ext = ".csv") tryCatch(readEnrichmentUserAnnotation(k432WriteLines(lines, ext), ...),
        error = function(cnd) cnd)
    # no usable column: one column, or no GO-like header and none chosen
    one_column <- refusal(c("gene", "g1"))
    expect_s3_class(one_column, "enrichment_user_annotation_unusable")
    expect_identical(conditionMessage(one_column), unname(texts[["unusable"]]))
    expect_s3_class(refusal(c("gene,annotation", "g1,GO:0006955")), "enrichment_user_annotation_unusable")
    expect_s3_class(refusal(c("gene,GO", "g1,GO:0006955"), id_column = "nothing"), "enrichment_user_annotation_unusable")
    # no valid pair
    none <- refusal(c("gene,GO", "g1,", "g2,xyz"))
    expect_s3_class(none, "enrichment_user_annotation_no_valid_pair")
    expect_identical(conditionMessage(none), unname(texts[["no_valid_pair"]]))
    # other term types
    other <- refusal(c("gene,GO", "g1,K00001", "g2,IPR000001", "g3,EC:1.1.1.1"))
    expect_s3_class(other, "enrichment_user_annotation_not_go")
    expect_identical(conditionMessage(other), unname(texts[["not_go"]]))
    expect_s3_class(other, "enrichment_user_annotation_refused")
})

test_that("KIT-432 T15: no identifier matching the data is refused, with the case-only and version-only counts", {
    k432SkipUnlessGoDb()
    refusal <- function(lines, data_ids) tryCatch(
        readEnrichmentUserAnnotation(k432WriteLines(lines), data_ids = data_ids), error = function(cnd) cnd)
    plain <- refusal(c("gene,GO", "g1,GO:0006955"), c("x1", "x2"))
    expect_s3_class(plain, "enrichment_user_annotation_no_id_match")
    expect_identical(conditionMessage(plain), unname(enrichmentUserAnnotationTexts()[["no_id_match"]]))
    expect_identical(plain$id_match$relaxed, 0L)
    case_only <- refusal(c("gene,GO", "ABC,GO:0006955", "def,GO:0005515"), c("abc", "other"))
    expect_s3_class(case_only, "enrichment_user_annotation_no_id_match")
    expect_identical(c(case_only$id_match$exact, case_only$id_match$case_only, case_only$id_match$version_only), c(0L, 1L, 0L))
    expect_match(conditionMessage(case_only), "1 identifiers would match if capital letters or version numbers were ignored.",
        fixed = TRUE)
    version_only <- refusal(c("gene,GO", "g1,GO:0006955", "g2.1,GO:0005515"), c("g1.3", "g2.7"))
    expect_identical(c(version_only$id_match$exact, version_only$id_match$case_only, version_only$id_match$version_only),
        c(0L, 0L, 2L))
    expect_match(conditionMessage(version_only), "2 identifiers would match", fixed = TRUE)
    # exact matching: a partial overlap is not refused and the count is reported
    res <- readEnrichmentUserAnnotation(k432WriteLines(c("gene,GO", "g1,GO:0006955", "G2,GO:0005515")),
        data_ids = c("g1", "g2"))
    expect_identical(res$counts$ids_matched, 1L)
})

test_that("KIT-432 T15 (Q432-05): the R code of the new files is ASCII, and a header with a byte-order mark reads the same", {
    for (file in c("func_enrichment_user_annotation.R", "func_enrichment_coverage.R", "func_trx_enrichment_ids.R")) {
        path <- testthat::test_path("..", "..", "R", file)
        testthat::skip_if_not(file.exists(path), "the package sources are not beside the tests")
        lines <- readLines(path, warn = FALSE, encoding = "bytes")
        expect_false(any(grepl("[^\\x01-\\x7F]", lines, perl = TRUE, useBytes = TRUE)), info = file)
    }
    path <- tempfile("k432-bom-", fileext = ".csv")
    writeBin(c(as.raw(c(0xEF, 0xBB, 0xBF)), charToRaw("id,GO\na,GO:0006955\nb,GO:0005515\n")), path)
    out <- readEnrichmentUserAnnotation(path)
    expect_identical(unname(out$columns[["id"]]), "id")
    expect_identical(nrow(out$pairs), 2L)
})
