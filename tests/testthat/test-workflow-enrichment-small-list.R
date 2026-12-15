# KIT-429 (FD-4): a per-omic pathway test on a list of 1 to 4 proteins is run as it is and flagged, never refused. Both
# routes of `processEnrichments` signal `small_list` (size = the proteins passing the cut-offs) in the non-empty branch;
# size 0 stays `no_list` and size 5 carries no flag. No service is called: g:Profiler's `perform_enrichment` is replaced by
# a recorder, and the clusterProfiler route runs the installed `enricher` on KIT-173's committed E. coli fixture
# (helper-go-propagation.R), as test-kit205-enrichment-background.R does. File-local copies of that file's fixture builders.

k429SkipUnlessKernel <- function() {
    testthat::skip_if_not_installed("GO.db")
    testthat::skip_if_not_installed("AnnotationDbi")
    testthat::skip_if_not_installed("clusterProfiler")
}

k429Ids <- local({
    cached <- NULL
    function() {
        if (is.null(cached)) {
            annotations <- goPropConvert(goPropReadTsv("uniprot-ecoli-83333.tsv.gz"))
            sets <- buildUniprotGoGeneSets(annotations, "none")$term2gene
            pairs <- unique(data.frame(term = as.character(sets[[1L]]), gene = as.character(sets[[2L]]),
                stringsAsFactors = FALSE))
            sizes <- table(pairs$term)
            term <- sort(names(sizes)[sizes >= 10L & sizes <= 40L], method = "radix")[[1L]]
            in_term <- sort(unique(pairs$gene[pairs$term == term]), method = "radix")
            pool <- sort(setdiff(unique(pairs$gene), in_term), method = "radix")
            pool_pairs <- pairs[pairs$gene %in% pool, , drop = FALSE]
            counts <- table(pool_pairs$term)
            big <- names(counts)[order(-as.integer(counts), names(counts), method = "radix")][[1L]]
            up <- sort(unique(pool_pairs$gene[pool_pairs$term == big]), method = "radix")[seq_len(15L)]
            rest <- setdiff(pool, up)
            down <- rest[seq(1L, by = 5L, length.out = 10L)]
            fill <- setdiff(rest[seq(3L, by = 5L, length.out = 120L)], down)[seq_len(85L)]
            cached <<- list(annotations = annotations, members = in_term[seq_len(10L)], up = up, down = down, fill = fill,
                others = c(up, down, fill))
        }
        cached
    }
})

#' One comparison's DA table on 120 proteins with `n_up` proteins up and `n_down` down at q < 0.05; the other proteins
#' have log2FC 0 and large p-values
k429Table <- function(n_up, n_down) {
    ids <- k429Ids()
    accessions <- c(ids$members, ids$others)
    planted_up <- ids$up[seq_len(n_up)]
    planted_down <- ids$down[seq_len(n_down)]
    p <- seq(0.5, 1, length.out = length(accessions))
    planted <- c(planted_up, planted_down)
    p[match(planted, accessions)] <- seq(1e-6, 1e-5, length.out = length(planted))[seq_along(planted)]
    log2fc <- ifelse(accessions %in% planted_up, 1, ifelse(accessions %in% planted_down, -1, 0))
    data.frame(Protein.IDs = accessions, raw_pvalue = p, fdr_qvalue = stats::p.adjust(p, method = "BH"), log2FC = log2fc,
        stringsAsFactors = FALSE)
}

k429Da <- function(tables) {
    methods::new("da_results_for_enrichment", contrasts = tibble::tibble(contrast = names(tables)), da_data = tables,
        design_matrix = data.frame(sample = "S1", stringsAsFactors = FALSE))
}

#' The signals of `multischolar_enrichment_no_identifiers` raised while `expr` runs, one row each
k429Signals <- function(expr) {
    got <- list()
    utils::capture.output(suppressMessages(suppressWarnings(withCallingHandlers(expr,
        multischolar_enrichment_no_identifiers = function(condition) got[[length(got) + 1L]] <<- condition))))
    data.frame(reason = vapply(got, \(x) x$reason, ""), direction = vapply(got, \(x) x$direction, ""),
        size = vapply(got, \(x) x$list_size, 1L), stringsAsFactors = FALSE)
}

k429Gprofiler <- function(tables, env = parent.frame()) {
    calls <- new.env()
    calls$ids <- list()
    testthat::local_mocked_bindings(perform_enrichment = function(data_subset, protein_id_column, direction, ...) {
        calls$ids[[direction]] <- sort(as.character(data_subset[[protein_id_column]]))
        NULL
    }, .env = env)
    dir <- withr::local_tempdir(.local_envir = env)
    signals <- k429Signals(processEnrichments(k429Da(tables), "9606", q_cutoff = 0.05, pathway_dir = dir,
        exclude_iea = FALSE, protein_id_column = "Protein.IDs", contrast_names = names(tables)))
    list(signals = signals, ids = calls$ids)
}

k429Cluster <- function(tables, env = parent.frame()) {
    testthat::local_mocked_bindings(saveSelfContainedWidget = function(...) invisible(NULL), .env = env)
    testthat::local_mocked_bindings(ggsave = function(...) invisible(NULL), .package = "ggplot2", .env = env)
    dir <- withr::local_tempdir(.local_envir = env)
    k429Signals(processEnrichments(k429Da(tables), "999999", q_cutoff = 0.05, pathway_dir = dir,
        go_annotations = k429Ids()$annotations, exclude_iea = FALSE, protein_id_column = "Protein.IDs",
        contrast_names = names(tables), go_propagation = "none"))
}

#' The (up, down) list sizes run: every size 0, 1, 4 and 5 appears in each direction
k429Cases <- list(c(0L, 1L), c(4L, 5L), c(1L, 0L), c(5L, 4L))

k429Expect <- function(signals, up, down, info) {
    reason <- function(direction) {
        rows <- signals[signals$direction == direction & signals$reason %in% c("no_list", "small_list"), , drop = FALSE]
        if (nrow(rows)) rows$reason else "none"
    }
    size <- function(direction) {
        rows <- signals[signals$direction == direction & signals$reason %in% c("no_list", "small_list"), , drop = FALSE]
        if (nrow(rows)) rows$size else NA_integer_
    }
    flag <- function(n) if (n == 0L) "no_list" else if (n < 5L) "small_list" else "none"
    expect_identical(reason("up"), flag(up), info = paste(info, "up", up))
    expect_identical(reason("down"), flag(down), info = paste(info, "down", down))
    if (up > 0L && up < 5L) expect_identical(size("up"), up, info = info)
    if (down > 0L && down < 5L) expect_identical(size("down"), down, info = info)
    expect_false("error" %in% signals$reason, info = info)
    expect_false("not_tested" %in% signals$reason, info = info)
}

test_that("KIT-429 criterion 7: the g:Profiler route flags lists of 1 to 4, tests them as they are, and flags neither 0 nor 5", {
    for (case in k429Cases) {
        run <- k429Gprofiler(list(k429 = k429Table(case[[1L]], case[[2L]])))
        k429Expect(run$signals, case[[1L]], case[[2L]], "gprofiler2")
        # The list is sent whole whatever its size (the result of the list is the base's).
        expect_identical(length(run$ids$up), case[[1L]])
        expect_identical(length(run$ids$down), case[[2L]])
    }
})

test_that("KIT-429 criterion 7: the clusterProfiler route flags lists of 1 to 4 and flags neither 0 nor 5", {
    k429SkipUnlessKernel()
    for (case in k429Cases) {
        k429Expect(k429Cluster(list(k429 = k429Table(case[[1L]], case[[2L]]))), case[[1L]], case[[2L]], "clusterprofiler")
    }
})

test_that("KIT-429 criterion 7: the flag is carried to the tab and its note, never refused and never 'not tested'", {
    signals <- list(
        structure(class = c("multischolar_enrichment_no_identifiers", "condition"), list(message = "small_list", call = NULL,
            contrast = "k429", direction = "up", list_size = 1L, reason = "small_list", route = "gprofiler2")),
        structure(class = c("multischolar_enrichment_no_identifiers", "condition"), list(message = "small_list", call = NULL,
            contrast = "k429", direction = "down", list_size = 4L, reason = "small_list", route = "gprofiler2")),
        structure(class = c("multischolar_enrichment_no_identifiers", "condition"), list(message = "no_list", call = NULL,
            contrast = "k429", direction = "up", list_size = 0L, reason = "no_list", route = "gprofiler2")))
    judged <- diaEnrichmentNoIdentifiers(signals, k429Da(list(k429 = k429Table(1L, 4L))))
    expect_null(judged$not_tested)
    expect_identical(judged$small_list$direction, c("up", "down"))
    expect_identical(judged$small_list$proteins, c(1L, 4L))
    expect_identical(judged$no_list$direction, "up")
    tab <- shiny::reactiveValues()
    holdOmicEnrichOptionalFields(tab, list(small_list = judged$small_list))
    held <- shiny::isolate(tab$enrichment_small_list)
    expect_identical(held$proteins, c(1L, 4L))
    results <- data.frame(directionality = c("positive", "negative"), stringsAsFactors = FALSE)
    text <- formatProtEnrichGprofilerSummaryText(results, smallList = held, selectedContrast = "k429")
    expect_match(text, "Up-regulated: this list has 1 protein. A result from a list this small rests on one to four proteins and may be unstable.",
        fixed = TRUE)
    expect_match(text, "Down-regulated: this list has 4 proteins.", fixed = TRUE)
    # A session without a small list prints the base text.
    expect_false(grepl("this list has", formatProtEnrichGprofilerSummaryText(results, selectedContrast = "k429"), fixed = TRUE))
})

test_that("KIT-429 criterion 7: the record's report map reads the outcome; a record without it reads 'not recorded'", {
    path <- withr::local_tempfile(fileext = ".json")
    jsonlite::write_json(list(steps = list(list(operation = "enrichment",
        outcomes = list(enrichment_lists_small = "B_vs_A: up (3)")))), path, auto_unbox = TRUE)
    expect_identical(workflowRecordReportParameters(path, list())$enrichment_lists_small, "B_vs_A: up (3)")
    jsonlite::write_json(list(steps = list(list(operation = "enrichment", outcomes = list(significance_rule = "qvalue")))),
        path, auto_unbox = TRUE)
    expect_identical(workflowRecordReportParameters(path, list())$enrichment_lists_small, "not recorded")
})

k429Formatter <- function(template) {
    lines <- readLines(system.file("reports", "proteomics", template, package = "MultiScholaR"), warn = FALSE,
        encoding = "UTF-8")
    start <- grep("^```\\{r GO Enrichment Section", lines)
    stopifnot(length(start) == 1L)
    end <- start + which(lines[-seq_len(start)] == "```")[[1L]]
    chunk <- tempfile(fileext = ".Rmd")
    writeLines(lines[start:end], chunk, useBytes = TRUE)
    code <- tempfile(fileext = ".R")
    suppressMessages(knitr::purl(chunk, output = code, quiet = TRUE, documentation = 0))
    exprs <- parse(code, keep.source = FALSE, encoding = "UTF-8")
    at <- which(vapply(exprs, function(e) is.call(e) && identical(e[[1L]], as.name("<-")) &&
        identical(e[[2L]], as.name("FormatGOEnrichment")), logical(1)))
    env <- new.env(parent = globalenv())
    eval(exprs[[at]], env)
    env$FormatGOEnrichment
}

test_that("KIT-429 criterion 7 (report): each proteomics template prints the Small list bullet only when the record holds it", {
    skip_if_not_installed("knitr")
    numbers <- list(ui_enrichment_organism_selected = "999999", ui_enrichment_up_lfc = 0, ui_enrichment_down_lfc = 0,
        ui_enrichment_q_value_cutoff = 0.05, ui_enrichment_database_source = "clusterprofiler")
    bullet <- paste0("• Small list: B_vs_A (up-regulated, 3 proteins). The list was tested as it is; a result from a ",
        "list this small rests on one to four proteins and may be unstable.")
    for (template in c("LFQ_report.rmd", "TMT_report.rmd", "DIANN_report.rmd", "DIANN_limpa_report.rmd")) {
        format <- k429Formatter(template)
        with_list <- as.character(format(c(numbers, list(enrichment_lists_small = "B_vs_A: up (3)"))))
        expect_true(grepl(bullet, with_list, fixed = TRUE), info = template)
        # (ii) a record without one, and (iii) a record made before KIT-429 or none at all: the base text.
        for (absent in list(numbers, c(numbers, list(enrichment_lists_small = "not recorded")))) {
            expect_false(grepl("Small list", as.character(format(absent)), fixed = TRUE), info = template)
        }
    }
})
