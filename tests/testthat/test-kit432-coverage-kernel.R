# KIT-432 Part 2, test 19 (kernel and Run parts): the coverage rule inside `processEnrichments()` on the clusterProfiler
# route, through the enrichment declaration's kernel (as test-kit215-not-tested-lists.R runs it). The share is the
# kernel's own `enrichmentGoTestable(...)$universe` over the tested proteins of a comparison that has a list. No service
# is called. Fixtures: direct synthetic annotations (`go_propagation = "none"`), and real GO ids for the aspect-root
# falsifier. Each row names the base value it fails at (function or argument absent).

library(testthat)

#' Direct annotations: one term holding `members`, in the shape `buildUniprotGoGeneSets()` reads
k432kAnnotations <- function(members) {
    ids <- "GO:0099901"
    out <- data.frame(Entry = members, go_id_go_biological_process = ids,
        go_term_go_biological_process = "k432 term 0099901", go_id_go_molecular_function = NA_character_,
        go_term_go_molecular_function = NA_character_, go_id_go_cellular_compartment = NA_character_,
        go_term_go_cellular_compartment = NA_character_, stringsAsFactors = FALSE)
    out[1L, c("go_id_go_molecular_function", "go_term_go_molecular_function")] <- c("GO:0099911", "k432 term 0099911")
    out[1L, c("go_id_go_cellular_compartment", "go_term_go_cellular_compartment")] <- c("GO:0099921",
        "k432 term 0099921")
    out
}

#' One comparison's DA table: the `up` proteins past the cutoffs, every other protein not
k432kTable <- function(proteins, up = character()) {
    data.frame(Protein.IDs = proteins, log2FC = ifelse(proteins %in% up, 2, 0.1),
        raw_pvalue = ifelse(proteins %in% up, 0.0001, 0.5), fdr_qvalue = ifelse(proteins %in% up, 0.001, 0.6),
        stringsAsFactors = FALSE)
}

#' A comparison of `n` tested proteins P001... of which the first `k` are annotated (the first five are its up list)
k432kContrast <- function(n, up = TRUE, prefix = "P") {
    proteins <- sprintf("%s%03d", prefix, seq_len(n))
    k432kTable(proteins, up = if (up) proteins[1:5] else character())
}

k432kCapture <- function(expr) {
    error <- NULL
    utils::capture.output(tryCatch(withCallingHandlers(expr, warning = function(w) invokeRestart("muffleWarning"),
        message = function(m) invokeRestart("muffleMessage")), error = function(e) {
        error <<- e
        NULL
    }))
    error
}

#' The installed `clusterProfiler::enricher`, wrapped: each call is logged
k432kWrapEnricher <- function(env = parent.frame()) {
    log <- new.env(parent = emptyenv())
    log$calls <- 0L
    real <- get("enricher", envir = asNamespace("clusterProfiler"))
    restore <- goPropReplaceBinding("clusterProfiler", "enricher", function(gene, ...) {
        log$calls <- log$calls + 1L
        real(gene = gene, ...)
    })
    withr::defer(restore(), envir = env)
    log
}

#' The enrichment declaration's kernel on `tables`; `extra` are added to the kernel's parameters
k432kKernel <- function(tables, annotations, extra = list(go_propagation = "none"), env = parent.frame()) {
    testthat::local_mocked_bindings(saveSelfContainedWidget = function(...) invisible(NULL), .env = env)
    testthat::local_mocked_bindings(ggsave = function(...) invisible(NULL), .package = "ggplot2", .env = env)
    da <- methods::new("da_results_for_enrichment", contrasts = tibble::tibble(contrasts = names(tables),
        friendly_names = sub("^group([A-Z])-group([A-Z])$", "\\1_vs_\\2", names(tables))), da_data = tables,
        design_matrix = data.frame(Run = "S1", stringsAsFactors = FALSE))
    parameters <- c(list(da_results = da, taxon_id = "999999", up_cutoff = 0, down_cutoff = 0, q_cutoff = 0.05,
        pathway_dir = withr::local_tempdir(.local_envir = env), go_annotations = annotations, exclude_iea = FALSE,
        protein_id_column = "Protein.IDs", contrast_names = names(tables), correction_method = "BH",
        process_fn = processEnrichments), extra)
    value <- NULL
    error <- k432kCapture(value <- diaEnrichmentOperation()$kernel(NULL, parameters, NULL))
    list(value = value, error = error, coverage = if (!is.null(value)) attr(value$results, "coverage"))
}

#' `k` annotated proteins out of the first of 100: the table and the annotation
k432kShare <- function(k, n = 100L) {
    members <- if (k > 0L) sprintf("P%03d", seq_len(k)) else character()
    list(tables = list(`groupB-groupA` = k432kContrast(n)),
        annotations = k432kAnnotations(c(members, sprintf("X%02d", seq_len(12L - min(k, 12L))))))
}

test_that("KIT-432 T19 (kernel): shares 0.60, 0.50, 0.49 and 0.10 run; only 0.49 and 0.10 warn; the share is the result's attribute", {
    skip_if_not_installed("clusterProfiler")
    expected <- list(`60` = c(0.60, FALSE), `50` = c(0.50, FALSE), `49` = c(0.49, TRUE), `10` = c(0.10, TRUE))
    for (k in names(expected)) {
        fixture <- k432kShare(as.integer(k))
        out <- k432kKernel(fixture$tables, fixture$annotations)
        expect_null(out$error, info = k)
        shares <- out$coverage$shares
        expect_identical(shares$tested, 100L, info = k)
        expect_identical(shares$annotated, as.integer(k), info = k)
        expect_equal(shares$share, expected[[k]][[1L]], info = k)
        expect_identical(shares$warn, as.logical(expected[[k]][[2L]]), info = k)
        expect_identical(out$coverage$warn, as.logical(expected[[k]][[2L]]), info = k)
    }
})

test_that("KIT-432 T19 (kernel): 0.09 is refused before any enricher call, with the class and the fields", {
    skip_if_not_installed("clusterProfiler")
    log <- k432kWrapEnricher()
    fixture <- k432kShare(9L)
    out <- k432kKernel(fixture$tables, fixture$annotations)
    expect_s3_class(out$error, "workflow_enrichment_coverage_too_low")
    expect_identical(log$calls, 0L)
    expect_null(out$value)
    expect_identical(out$error$annotated, 9L)
    expect_identical(out$error$tested, 100L)
    expect_identical(out$error$label, "B_vs_A")
    expect_false(grepl("10.0 percent", conditionMessage(out$error), fixed = TRUE))
    # the word of the sentence follows the omic
    genes <- k432kKernel(fixture$tables, fixture$annotations, list(go_propagation = "none", coverage_noun = "genes",
        coverage_strain_hint = FALSE))
    expect_match(conditionMessage(genes$error), "of the genes in the comparison B_vs_A", fixed = TRUE)
    expect_false(grepl("strain", conditionMessage(genes$error), fixed = TRUE))
    expect_match(conditionMessage(out$error), "of the proteins in the comparison B_vs_A", fixed = TRUE)
    expect_match(conditionMessage(out$error), "strain's taxon", fixed = TRUE)
})

test_that("KIT-432 T19 (kernel): two comparisons at 0.60 and 0.08 are refused once, naming the lower", {
    skip_if_not_installed("clusterProfiler")
    members <- c(sprintf("P%03d", 1:60), sprintf("Q%03d", 1:8))
    tables <- list(`groupB-groupA` = k432kContrast(100L), `groupC-groupA` = k432kContrast(100L, prefix = "Q"))
    out <- k432kKernel(tables, k432kAnnotations(members))
    expect_s3_class(out$error, "workflow_enrichment_coverage_too_low")
    expect_identical(out$error$label, "C_vs_A")
    expect_identical(out$error$annotated, 8L)
})

test_that("KIT-432 T19 (kernel): a comparison with no list at 0.00 beside a listed one at 0.60 is not judged", {
    skip_if_not_installed("clusterProfiler")
    tables <- list(`groupB-groupA` = k432kContrast(100L), `groupC-groupA` = k432kContrast(40L, up = FALSE, prefix = "V"))
    out <- k432kKernel(tables, k432kAnnotations(sprintf("P%03d", 1:60)))
    expect_null(out$error)
    shares <- out$coverage$shares
    expect_identical(shares$judged, c(TRUE, FALSE))
    expect_identical(shares$annotated, c(60L, 0L))
    expect_identical(shares$warn, c(FALSE, FALSE))
})

test_that("KIT-432 T19 (kernel, V4): a listed comparison with no annotated protein keeps KIT-215's refusal, not the coverage one", {
    skip_if_not_installed("clusterProfiler")
    tables <- list(`groupB-groupA` = k432kContrast(100L, prefix = "V"), `groupC-groupA` = k432kContrast(100L))
    out <- k432kKernel(tables, k432kAnnotations(sprintf("P%03d", 1:5)))
    expect_s3_class(out$error, "workflow_enrichment_no_identifiers")
    expect_false(inherits(out$error, "workflow_enrichment_coverage_too_low"))
})

test_that("KIT-432 T19 (kernel): a gene whose only GO id is an aspect root is unannotated (the numerator is the kernel's universe)", {
    skip_if_not_installed("GO.db")
    skip_if_not_installed("AnnotationDbi")
    skip_if_not_installed("clusterProfiler")
    proteins <- sprintf("P%03d", 1:100)
    gene_go <- data.frame(Entry = proteins[1:90], go_id = c(rep("GO:0006955", 30L), rep("GO:0008150", 60L)),
        stringsAsFactors = FALSE)
    annotations <- trxEnrichmentAnnotationTable(gene_go, proteins)$annotations
    out <- k432kKernel(list(`groupB-groupA` = k432kContrast(100L)), annotations, list())
    expect_null(out$error)
    expect_identical(out$coverage$shares$annotated, 30L) # 90 have a GO id in the table; 60 of them only the root
    expect_true(out$coverage$warn)
})

test_that("KIT-432 T19 (kernel, channel V1): the attribute holds what the notices show", {
    skip_if_not_installed("clusterProfiler")
    fixture <- k432kShare(49L)
    out <- k432kKernel(fixture$tables, fixture$annotations, list(go_propagation = "none", coverage_noun = "genes"))
    coverage <- out$coverage
    expect_identical(coverage$noun, "genes")
    notices <- enrichmentCoverageNotices(coverage)
    expect_match(notices$share, "49 of 100 tested genes (49.0 percent)", fixed = TRUE)
    expect_match(notices$warning, "only 49.0 percent of the tested genes", fixed = TRUE)
    expect_identical(coverage$floors$warn, ENRICHMENT_COVERAGE_WARN_BELOW)
    expect_identical(coverage$floors$refuse, ENRICHMENT_COVERAGE_REFUSE_BELOW)
})
