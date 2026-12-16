# KIT-432 Part 2, test 19 (unit parts): the annotation coverage rule of the gene-level clusterProfiler routes. The share is
# the kernel's own number (`enrichmentGoTestable(...)$universe` over each comparison's tested genes); it is always shown,
# warns strictly below 50 percent and refuses strictly below 10 percent, on the exact fraction. The call from
# `processEnrichments()`, the result attribute and the KIT-215 refusal itself wait for KIT-418 (their rows are not here).

k432Genes <- function(n, prefix = "g") sprintf("%s%04d", prefix, seq_len(n))

#' A term table (TERM, GENE) in which the first `annotated` of `tested` genes carry one term
k432Term2gene <- function(tested, annotated, term = "GO:0006955") {
    data.frame(TERM = rep(term, annotated), GENE = tested[seq_len(annotated)], stringsAsFactors = FALSE)
}

k432Cover <- function(tested, annotated, noun = "genes", strain_hint = FALSE) {
    enrichmentCoverage(k432Term2gene(tested, annotated), list(c1 = tested), c(c1 = TRUE), noun = noun,
        strain_hint = strain_hint)
}

test_that("KIT-432 T19: the floors are package constants held as exact fractions", {
    expect_identical(ENRICHMENT_COVERAGE_WARN_BELOW, c(1L, 2L))
    expect_identical(ENRICHMENT_COVERAGE_REFUSE_BELOW, c(1L, 10L))
})

test_that("KIT-432 T19: shares 0.60 and 0.50 show the share without a warning", {
    tested <- k432Genes(100)
    for (annotated in c(60L, 50L)) {
        coverage <- k432Cover(tested, annotated)
        expect_identical(coverage$shares$annotated, annotated, info = annotated)
        expect_identical(coverage$shares$tested, 100L, info = annotated)
        expect_false(coverage$shares$warn, info = annotated)
        expect_false(coverage$warn, info = annotated)
        expect_identical(coverage$shares$percent, sprintf("%.1f", annotated), info = annotated)
        expect_length(enrichmentCoverageNotices(coverage)$share, 1L)
        expect_length(enrichmentCoverageNotices(coverage)$warning, 0L)
    }
})

test_that("KIT-432 T19: shares 0.49 and 0.10 warn and run", {
    tested <- k432Genes(100)
    for (annotated in c(49L, 10L)) {
        coverage <- k432Cover(tested, annotated)
        expect_true(coverage$shares$warn, info = annotated)
        expect_true(coverage$warn, info = annotated)
        notices <- enrichmentCoverageNotices(coverage)
        expect_length(notices$warning, 1L)
        expect_match(notices$warning, sprintf("only %d.0 percent of the tested genes", annotated), fixed = TRUE)
        expect_match(notices$warning, "not a random sample of the genome", fixed = TRUE)
    }
})

test_that("KIT-432 T19: share 0.09 is refused before anything runs, with the classed condition and the DRAFT sentence", {
    tested <- k432Genes(100)
    cnd <- tryCatch(k432Cover(tested, 9L), error = function(e) e)
    expect_s3_class(cnd, "workflow_enrichment_coverage_too_low")
    expect_identical(cnd$contrast, "c1")
    expect_identical(c(cnd$annotated, cnd$tested), c(9L, 100L))
    expect_identical(cnd$percent, "9.0")
    expect_match(conditionMessage(cnd), "^Below 10 percent of the genes in the comparison c1 have a Gene Ontology annotation")
    expect_match(conditionMessage(cnd), "so no enrichment was run.", fixed = TRUE)
    expect_false(grepl("10.0 percent", conditionMessage(cnd), fixed = TRUE))
    # The proteomics noun, and the strain hint of the UniProt route.
    proteins <- tryCatch(k432Cover(k432Genes(100, "P"), 9L, noun = "proteins", strain_hint = TRUE), error = function(e) e)
    expect_match(conditionMessage(proteins), "Below 10 percent of the proteins in the comparison c1", fixed = TRUE)
    expect_match(conditionMessage(proteins), "try the strain's taxon in the Taxon field.", fixed = TRUE)
})

test_that("KIT-432 T19: the comparison is on the exact fraction, never the rounded display", {
    # 7 of 70 is exactly 10 percent: not refused (as a decimal, 0.1 * 70 is 7.000000000000001).
    on_floor <- k432Cover(k432Genes(70), 7L)
    expect_true(on_floor$shares$warn)
    expect_identical(on_floor$shares$percent, "10.0")
    expect_error(k432Cover(k432Genes(70), 6L), class = "workflow_enrichment_coverage_too_low")
    # 35 of 70 is exactly 50 percent: no warning; 34 of 70 warns.
    expect_false(k432Cover(k432Genes(70), 35L)$shares$warn)
    expect_true(k432Cover(k432Genes(70), 34L)$shares$warn)
    # 996 of 10000 is 9.96 percent: refused, and never printed as 10 percent.
    cnd <- tryCatch(k432Cover(k432Genes(10000), 996L), error = function(e) e)
    expect_s3_class(cnd, "workflow_enrichment_coverage_too_low")
    expect_identical(cnd$percent, "9.9")
    expect_false(grepl("10.0 percent", conditionMessage(cnd), fixed = TRUE))
    expect_match(conditionMessage(cnd), "^Below 10 percent")
    # 4999 of 10000 warns and is printed below 50.
    near <- k432Cover(k432Genes(10000), 4999L)
    expect_true(near$shares$warn)
    expect_identical(near$shares$percent, "49.9")
})

test_that("KIT-432 T19: two comparisons with shares 0.60 and 0.08 are refused once, naming the lower", {
    a <- k432Genes(100, "a")
    b <- k432Genes(100, "b")
    term2gene <- rbind(k432Term2gene(a, 60L), k432Term2gene(b, 8L))
    cnd <- tryCatch(enrichmentCoverage(term2gene, list(c1 = a, c2 = b), c(c1 = TRUE, c2 = TRUE)), error = function(e) e)
    expect_s3_class(cnd, "workflow_enrichment_coverage_too_low")
    expect_identical(cnd$contrast, "c2")
    expect_match(conditionMessage(cnd), "in the comparison c2 ", fixed = TRUE)
    # a display label replaces the name in the sentence
    labelled <- tryCatch(enrichmentCoverage(term2gene, list(c1 = a, c2 = b), c(c1 = TRUE, c2 = TRUE),
        labels = c(c1 = "A vs B", c2 = "C vs B")), error = function(e) e)
    expect_match(conditionMessage(labelled), "in the comparison C vs B ", fixed = TRUE)
})

test_that("KIT-432 T19: a comparison with no list is not judged", {
    a <- k432Genes(100, "a")
    b <- k432Genes(100, "b")
    coverage <- enrichmentCoverage(k432Term2gene(a, 60L), list(c1 = a, c2 = b), c(c1 = TRUE, c2 = FALSE))
    expect_identical(coverage$shares$judged, c(TRUE, FALSE))
    expect_identical(coverage$shares$annotated, c(60L, 0L))
    expect_identical(coverage$shares$warn, c(FALSE, FALSE))
    expect_false(coverage$warn)
})

test_that("KIT-432 T19 (V4): a listed comparison at 0 annotated leaves the refusal to KIT-215's check", {
    a <- k432Genes(100, "a")
    b <- k432Genes(100, "b")
    term2gene <- k432Term2gene(b, 5L)
    # 0 and 5 percent, both listed: no coverage refusal is raised here; KIT-215's refusal (class
    # workflow_enrichment_no_identifiers, its message) is raised by the kernel's loop, which the integration test checks.
    coverage <- enrichmentCoverage(term2gene, list(c1 = a, c2 = b), c(c1 = TRUE, c2 = TRUE))
    expect_identical(coverage$shares$annotated, c(0L, 5L))
    expect_identical(coverage$shares$warn, c(TRUE, TRUE))
    # without the zero comparison the 5 percent one is refused
    expect_error(enrichmentCoverage(term2gene, list(c2 = b), c(c2 = TRUE)), class = "workflow_enrichment_coverage_too_low")
})

test_that("KIT-432 T19: the numerator is the kernel's annotated genes; genes with only aspect roots are unannotated", {
    testthat::skip_if_not_installed("GO.db")
    testthat::skip_if_not_installed("AnnotationDbi")
    tested <- k432Genes(100)
    pairs <- function(n_annotated) {
        data.frame(Entry = tested, go_id = c(rep("GO:0006955", n_annotated), rep("GO:0008150", 100L - n_annotated)),
            stringsAsFactors = FALSE)
    }
    sets <- function(n_annotated) buildUniprotGoGeneSets(enrichmentGoAnnotationShape(pairs(n_annotated)),
        goPropagationShipped)
    # 60 genes with a real term, 40 with only the biological process root: the share is 60, not 100.
    sixty <- enrichmentCoverage(sets(60L)$term2gene, list(c1 = tested), c(c1 = TRUE))
    expect_identical(sixty$shares$annotated, 60L)
    expect_identical(sixty$shares$tested, 100L)
    # 5 with a real term and 95 root-only: refused (a count of "has a GO id" would be 100 percent).
    expect_error(enrichmentCoverage(sets(5L)$term2gene, list(c1 = tested), c(c1 = TRUE)),
        class = "workflow_enrichment_coverage_too_low")
})

test_that("KIT-432 T19: the same rule runs on a proteomics id column with the proteins noun", {
    accessions <- sprintf("P%05d", seq_len(100))
    cover <- function(annotated) enrichmentCoverage(
        data.frame(TERM = rep("GO:0006955", annotated), GENE = accessions[seq_len(annotated)], stringsAsFactors = FALSE),
        list(B_vs_A = accessions), c(B_vs_A = TRUE), noun = "proteins")
    expect_false(cover(50L)$warn)
    warned <- cover(30L)
    expect_true(warned$warn)
    expect_match(enrichmentCoverageNotices(warned)$share, "30 of 100 tested proteins (30.0 percent)", fixed = TRUE)
    cnd <- tryCatch(cover(5L), error = function(e) e)
    expect_s3_class(cnd, "workflow_enrichment_coverage_too_low")
    expect_match(conditionMessage(cnd), "Below 10 percent of the proteins in the comparison B_vs_A", fixed = TRUE)
})
