# The proteomics reports' GO section prints the terms the analysis found, or says that there are none, and never a fixed
# finding. Each case renders the real shipped template to Word through `RenderReport` and reads the .docx text; the
# publication folder and its enrichment workbook are made by the copy itself from hand-written result tables in the two
# methods' column layouts.

uxrTemplates <- c("DIANN_limpa_report.rmd", "DIANN_report.rmd", "LFQ_report.rmd", "TMT_report.rmd")

# The sentences the DIA-limpa template printed for every data set, and the wrong file name of all four.
uxrOld <- c("Key findings from the GO", "cellular stress response", "vesicular transport",
    "mitochondria and endoplasmic reticulum", "redox reactions", "showed differential regulation",
    "'Pathway_enrichment_results.xlsx'", "\u2018Pathway_enrichment_results.xlsx\u2019")

uxrTable <- function(method, names, significant) {
    values <- seq_along(names) * 1e-4
    ids <- sprintf("GO:%07d", seq_along(names))
    if (identical(method, "clusterprofiler")) {
        data.frame(ID = ids, Description = names, source = "GO:BP", term = names, qvalue = values,
            p_adjust_family = values, family_size = 808L, significant = significant)
    } else {
        data.frame(query = "query_1", significant = significant, p_value = values, term_id = ids, source = "GO:BP",
            term_name = names, p_adjust_method = "g:SCS")
    }
}

# A finished project: `tables` is a named list of result tables ("<contrast>_<direction>"), `ran` whether the record holds
# an enrichment step. Returns the rendered report's text.
uxrReport <- function(template, method, tables = list(), ran = TRUE, block = TRUE, step = NULL) {
    root <- withr::local_tempdir()
    paths <- list(base_dir = root, source_dir = file.path(root, "scripts", "proteomics"),
        results_dir = file.path(root, "results"), results_summary_dir = file.path(root, "summary"),
        publication_graphs_dir = file.path(root, "graphs"), time_dir = file.path(root, "time"),
        qc_dir = file.path(root, "qc"), da_output_dir = file.path(root, "da"), pathway_dir = file.path(root, "pathway"),
        feature_qc_dir = file.path(root, "feature_qc"))
    for (path in unlist(paths)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    paths$qc_figures_dir <- file.path(paths$results_summary_dir, "QC_figures")
    paths$publication_figures_dir <- file.path(paths$results_summary_dir, "Publication_figures")
    paths$publication_tables_dir <- file.path(paths$results_summary_dir, "Publication_tables")
    for (name in names(tables)) readr::write_tsv(tables[[name]],
        file.path(paths$pathway_dir, paste0(name, "_enrichment_results.tsv")))

    copy <- copyToResultsSummary
    environment(copy) <- list2env(list(getProjectPaths = function(...) paths), parent = environment(copyToResultsSummary))
    design <- data.frame(Run = c("KO_1", "KO_2", "WT_1", "WT_2"), group = c("KO", "KO", "WT", "WT"),
        replicates = c(1L, 2L, 1L, 2L), tech_rep_group = c("KO_1", "KO_2", "WT_1", "WT_2"))
    utils::capture.output(suppressWarnings(suppressMessages(
        copy("proteomics", "uxr", data.frame(contrasts = "groupKO-groupWT"), design, force = TRUE))))
    for (folder in c(paths$qc_figures_dir, paths$publication_figures_dir, paths$publication_tables_dir)) {
        dir.create(folder, recursive = TRUE, showWarnings = FALSE)
    }

    # Declared edit: an enrichment follows a differential analysis, so the project holds its result table.
    file.create(file.path(paths$da_output_dir, "da_proteins_long_annot.xlsx"))
    readr::write_tsv(design, file.path(paths$source_dir, "design_matrix.tab"))
    writeLines(c("Study Parameters", "================", "", "Basic Information:", "-----------------",
        "Workflow Name: uxr", "Description: enrichment text", "", "Workflow Parameters:", "-------------------", "",
        "  Parameters from Final S4 Object:", "  --------------------------------", "[deAnalysisParameters]",
        "  formula_string = ~ 0 + group", "",
        if (block) c("  User Interface Parameters:", "  -------------------------",
            "[Enrichment Analysis UI Parameters]", "  up_log2fc_cutoff = 0", "  down_log2fc_cutoff = 0",
            "  q_value_cutoff = 0.05", "  organism_selected = 9606",
            paste("  database_source =", if (ran) method else "N/A"), ""),
        "Contrasts:", "----------", "   KO_vs_WT=groupKO-groupWT"), file.path(paths$source_dir, "study_parameters.txt"))
    if (ran) jsonlite::write_json(list(steps = list(c(list(order = 1L, operation = "enrichment"),
        if (is.null(step)) list(parameters = list()) else step, list(outcomes = list()))), analyses = list(differential_abundance = list(model = list(model = "limma")))),
        file.path(paths$source_dir, "analysis_record.json"),
        auto_unbox = TRUE)
    file.copy(system.file("reports", "proteomics", template, package = "MultiScholaR"),
        file.path(paths$source_dir, template))

    had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)
    old <- if (had) get("project_dirs", envir = .GlobalEnv)
    withr::defer(if (had) assign("project_dirs", old, envir = .GlobalEnv) else rm("project_dirs", envir = .GlobalEnv))
    assign("project_dirs", list(proteomics = paths), envir = .GlobalEnv)
    rendered <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(
        rendered <- RenderReport("proteomics", "uxr", rmd_filename = template))))
    stopifnot(!is.null(rendered), file.exists(rendered))
    folder <- withr::local_tempdir()
    utils::unzip(rendered, "word/document.xml", exdir = folder)
    text <- paste(readLines(file.path(folder, "word", "document.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
    text <- gsub("<[^>]+>", "", gsub("</w:p>", " ", text, fixed = TRUE))
    text <- gsub("&amp;", "&", gsub("&apos;", "'", gsub("&quot;", "\"", text, fixed = TRUE), fixed = TRUE), fixed = TRUE)
    gsub("[[:space:]]+", " ", text)
}

uxrHas <- function(text, phrase) grepl(phrase, text, fixed = TRUE)

uxrExpectNoOld <- function(text, info) {
    for (phrase in uxrOld) expect_false(uxrHas(text, phrase), info = paste(info, phrase))
    expect_false(uxrHas(text, "Error running Main function"), info = info)
}

uxrNotRun <- "No enrichment result of the current differential analysis is included"

test_that("an enrichment that was not run is said not to be included, and no finding is printed", {
    skip_if_not(rmarkdown::pandoc_available())
    text <- uxrReport("DIANN_limpa_report.rmd", "clusterprofiler", ran = FALSE)
    expect_true(uxrHas(text, uxrNotRun))
    expect_false(uxrHas(text, "significant term"))
    uxrExpectNoOld(text, "not run")
})

test_that("an enrichment with no significant term says so (clusterProfiler and g:Profiler)", {
    skip_if_not(rmarkdown::pandoc_available())
    none <- c("alpha process", "beta process")
    text <- uxrReport("DIANN_limpa_report.rmd", "clusterprofiler",
        list(KO_vs_WT_up = uxrTable("clusterprofiler", none, c(FALSE, FALSE))))
    expect_true(uxrHas(text, "KO_vs_WT, up-regulated: no term was significant (808 terms tested)."))
    for (name in none) expect_false(uxrHas(text, name), info = name)
    expect_false(uxrHas(text, uxrNotRun))
    uxrExpectNoOld(text, "clusterProfiler none")

    # g:Profiler writes no table for a list without a significant term.
    text <- uxrReport("DIANN_limpa_report.rmd", "gprofiler2")
    expect_true(uxrHas(text, "No term is listed: this enrichment analysis saved no result table."))
    expect_false(uxrHas(text, uxrNotRun))
    uxrExpectNoOld(text, "g:Profiler none")
})

test_that("the printed terms are the saved tables' significant terms, per comparison and direction", {
    skip_if_not(rmarkdown::pandoc_available())
    up <- sprintf("upward process %02d", 1:12)
    down <- c("downward process one", "downward process two", "unflagged process")
    for (method in c("clusterprofiler", "gprofiler2")) {
        for (template in if (identical(method, "clusterprofiler")) uxrTemplates else uxrTemplates[[1L]]) {
            info <- paste(template, method)
            text <- uxrReport(template, method, list(KO_vs_WT_up = uxrTable(method, up, rep(TRUE, 12L)),
                KO_vs_WT_down = uxrTable(method, down, c(TRUE, TRUE, FALSE))))
            tested <- if (identical(method, "clusterprofiler")) " (808 terms tested)" else ""
            expect_true(uxrHas(text, paste0("KO_vs_WT, up-regulated: 10 of 12 significant terms shown", tested, ".")),
                info = info)
            expect_true(uxrHas(text, paste0("KO_vs_WT, down-regulated: 2 of 2 significant terms shown", tested, ".")),
                info = info)
            expect_true(uxrHas(text, "upward process 01 (GO:BP, GO:0000001, adjusted p-value 1e-04)"), info = info)
            for (name in c(up[1:10], down[1:2])) expect_true(uxrHas(text, name), info = paste(info, name))
            for (name in c(up[11:12], down[3L])) expect_false(uxrHas(text, name), info = paste(info, name))
            expect_true(uxrHas(text, "Pathway_enrichment_results_proteomics.xlsx"), info = info)
            uxrExpectNoOld(text, info)
        }
    }
})

# A loaded session does not restore the enrichment block of study_parameters.txt: the record's enrichment step says what
# ran, and what is not recorded is not stated.
uxrStep <- function(method, q = 0.0123) {
    value <- function(name, value) list(name = name, source = "provenance",
        value = list(type = if (is.numeric(value)) "double" else "character", value = value, length = 1L))
    list(description = sprintf("Enrichment analysis completed using %s for contrast: KO_vs_WT", method),
        parameters = list(value("up_cutoff", 0), value("down_cutoff", 0), value("q_cutoff", q),
            value("correction_method", "gSCS"), value("taxon_id", 9606)))
}

test_that("without the block every template names the method and cutoff of the record, or says they are not recorded", {
    skip_if_not(rmarkdown::pandoc_available())
    for (template in uxrTemplates) {
        for (block in c(FALSE, TRUE)) {
            # with a block that says clusterProfiler, the record still wins
            text <- uxrReport(template, "clusterprofiler", block = block, step = uxrStep("gprofiler2"))
            expect_true(uxrHas(text, "performed with g:Profiler"), info = template)
            expect_true(uxrHas(text, "with g:SCS correction of the p-values"), info = template)
            expect_true(uxrHas(text, "adjusted p-value was below 0.0123"), info = template)
            expect_false(uxrHas(text, "clusterProfiler"), info = template)
        }
        text <- uxrReport(template, "gprofiler2", block = FALSE, step = uxrStep("clusterprofiler"))
        expect_true(uxrHas(text, "tested with clusterProfiler"), info = template)
        expect_false(uxrHas(text, "performed with g:Profiler"), info = template)
        text <- uxrReport(template, "gprofiler2", block = FALSE)
        expect_true(uxrHas(text, "The enrichment method and the multiple testing correction are not recorded"), info = template)
        expect_true(uxrHas(text, "The enrichment cutoff is not recorded."), info = template)
        expect_true(uxrHas(text, "The fold change cutoff is not recorded."), info = template)
        for (phrase in c("clusterProfiler", "using the Benjamini-Hochberg method", "No fold change cutoff was applied"))
            expect_false(uxrHas(text, phrase), info = paste(template, phrase))
    }
})

# The tables a session load moved aside are named, not passed over as an analysis without a result table.
test_that("result tables that are not in the project are found, named and said in the report", {
    results <- methods::new("EnrichmentResults", contrasts = tibble::tibble(), enrichment_data = list(
        "groupKO-groupWT" = list(up = list(result = data.frame(term_id = "GO:1")), down = NULL)))
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        withWorkflowStateScope = function(manager, code) code(),
        diaEnrichmentProduct = function(...) list(state = "enriched"),
        readDIAStateObject = function(...) results, .package = "MultiScholaR")
    folder <- withr::local_tempdir()
    name <- "groupKO-groupWT_up_enrichment_results.tsv"
    bus <- list(state_manager = NULL)
    expect_identical(workflowEnrichmentMissingFiles(bus, "proteomics", folder), name)
    writeLines(c("term_id", "GO:1"), file.path(folder, name))
    expect_identical(workflowEnrichmentMissingFiles(bus, "proteomics", folder), character())
    expect_identical(workflowEnrichmentMissingFiles(bus, "lipidomics", folder), character())
    file.create(file.path(folder, reportEnrichmentNotHeldName("proteomics")))
    expect_match(reportEnrichmentFindings(folder), "are not in this project's folder", fixed = TRUE)
    expect_match(omicSummaryNotCopiedText(list(list(type = "enrichment_missing", display_name = "Enrichment results"))),
        "run the enrichment analysis again", fixed = TRUE)
})

# A list with no significant term still has its table: the object's own row count leaves those terms out.
test_that("a clusterProfiler table without a significant term is still named when it is not in the project", {
    # the class is enrichit's; new() does not find it until that namespace is loaded
    testthat::skip_if_not_installed("enrichit")
    loadNamespace("enrichit")

    term <- data.frame(ID = "GO:1", Description = "one", GeneRatio = "1/10", BgRatio = "5/100", pvalue = 0.9,
        p.adjust = 0.9, qvalue = 0.9, geneID = "A", Count = 1L, row.names = "GO:1")
    object <- methods::new("enrichResult", result = term, pvalueCutoff = 0.05, qvalueCutoff = 0.05, pAdjustMethod = "BH")
    results <- methods::new("EnrichmentResults", contrasts = tibble::tibble(), enrichment_data = list(
        "groupKO-groupWT" = list(up = object, down = list(result = object))))
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        withWorkflowStateScope = function(manager, code) code(),
        diaEnrichmentProduct = function(...) list(state = "enriched"),
        readDIAStateObject = function(...) results, .package = "MultiScholaR")
    expect_identical(workflowEnrichmentMissingFiles(list(state_manager = NULL), "proteomics", withr::local_tempdir()),
        paste0("groupKO-groupWT_", c("up", "down"), "_enrichment_results.tsv"))
})

# A later run that the loaded session does not have writes tables under the same names: they are not this analysis's.
test_that("a table of another run under the same name is not taken as the analysis's table", {
    # the class is enrichit's; new() does not find it until that namespace is loaded
    testthat::skip_if_not_installed("enrichit")
    loadNamespace("enrichit")

    stored <- data.frame(term_id = c("GO:1", "GO:2"), p_value = c(1e-04, 0.02))
    term <- data.frame(ID = "GO:1", Description = "one", GeneRatio = "1/10", BgRatio = "5/100", pvalue = 0.5,
        p.adjust = 0.5, qvalue = 0.5, geneID = "A", Count = 1L, row.names = "GO:1")
    object <- methods::new("enrichResult", result = term, pvalueCutoff = 0.05, qvalueCutoff = 0.05, pAdjustMethod = "BH")
    empty <- list(result = stored[0L, ])
    results <- methods::new("EnrichmentResults", contrasts = tibble::tibble(), enrichment_data = list(
        "a b" = list(up = list(result = stored), down = object), "c" = list(up = empty, down = list(result = stored))))
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        withWorkflowStateScope = function(manager, code) code(),
        diaEnrichmentProduct = function(...) list(state = "enriched"),
        readDIAStateObject = function(...) results, .package = "MultiScholaR")
    folder <- withr::local_tempdir()
    write <- function(table, name) readr::write_tsv(table, file.path(folder, paste0(name, "_enrichment_results.tsv")))
    write(stored[2:1, ], "a b_up") # the same terms in another order
    write(term, "a b_down")
    write(stored, "c_up") # the analysis had no term here
    write(data.frame(term_id = "GO:9", p_value = 0.01), "c_down")
    unheld <- workflowEnrichmentUnheld(list(state_manager = NULL), "proteomics", folder)
    expect_identical(unheld$missing, "c_down_enrichment_results.tsv")
    expect_identical(unheld$other, c("c_up_enrichment_results.tsv", "c_up_enrichment_plot.html", "c_up_enrichment_plot.png",
        "c_down_enrichment_results.tsv", "c_down_enrichment_plot.html", "c_down_enrichment_plot.png"))
    write(transform(stored, p_value = p_value * 2), "a b_up")
    expect_true("a_b_up_enrichment_plot.png" %in%
        workflowEnrichmentUnheld(list(state_manager = NULL), "proteomics", folder)$other)
})
