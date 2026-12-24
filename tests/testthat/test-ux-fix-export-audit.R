# The faults an audit found in the export, summary and copy repairs. The fixtures and helpers are those of the two test
# files of those repairs.
for (file in c("test-ux-fix-export.R", "test-ux-fix-report-enrichment.R")) {
    for (e in parse(testthat::test_path(file))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
}

uxaProject <- function(fixture, norm, envir = parent.frame()) {
    paths <- uxfPaths(envir)
    paths$base_dir <- fixture$root
    paths$source_dir <- fixture$paths$source_dir
    paths$feature_qc_dir <- paths$protein_qc_dir <- fixture$paths$protein_qc_dir
    writeLines("Study Parameters", file.path(paths$source_dir, "study_parameters.txt"))
    fixture$workflow$export_session_for_copy <- function() uxaExport(fixture, norm)
    list(proteomics = paths)
}

# The session export as the Export button runs it.
uxaExport <- function(fixture, norm) {
    protNormCoreQuiet(shiny::withReactiveDomain(shiny::MockShinySession$new(), withDIAStateScope(fixture$manager, function()
        runProtNormExportSessionWorkflow(workflowData = fixture$workflow, normData = norm, input = uxfSettings,
            sourceDir = fixture$paths$source_dir))))
}

uxaCopy <- function(fixture, dirs) {
    uxfGlobalDirs()
    if (exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv)
    notes <- character()
    out <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fixture$manager, function() {
        out <<- copyWorkflowSummaryResults(omicGuiConfig("proteomics")$summary, fixture$workflow, dirs, "proteomics", "uxa",
            "d", argsSaved = TRUE, notify = function(message, type, duration) notes <<- c(notes, message))
    }))))
    ready <- tryCatch({
        assertDIAExportReady(fixture$manager)
        "ready"
    }, error = function(e) cli::ansi_strip(conditionMessage(e)))
    list(error = out$error, notes = paste(notes, collapse = "\n"), ready = ready,
        archive = file.path(dirs$proteomics$results_summary_dir, "Publication_tables", "filtered_session.msdia.tar"))
}

test_that("a session file Copy cannot write blocks neither the copy nor the analysis, and is named", {
    uxfShiny()
    for (earlier in c(FALSE, TRUE)) {
        fixture <- uxfOwner()
        norm <- new.env(parent = emptyenv())
        uxfNormalise(fixture, norm)
        uxfSkipCorrelation(fixture, norm)
        dirs <- uxaProject(fixture, norm)
        blocked <- file.path(fixture$paths$source_dir, "filtered_session_summary.txt")
        if (earlier) {
            uxaExport(fixture, norm)
            uxfNormalise(fixture, norm)
            uxfSkipCorrelation(fixture, norm)
        }
        unlink(blocked)
        dir.create(blocked)
        for (press in 1:2) {
            info <- paste("earlier export", earlier, "press", press)
            copy <- uxaCopy(fixture, dirs)
            expect_null(copy$error, info = info)
            expect_identical(copy$ready, "ready", info = info)
            expect_match(copy$notes, "Session file to reopen this analysis", fixed = TRUE, info = info)
            expect_false(grepl("pending", copy$notes), info = info)
            expect_false(file.exists(copy$archive), info = info)
        }
        unlink(blocked, recursive = TRUE)
        copy <- uxaCopy(fixture, dirs)
        expect_null(copy$error)
        expect_true(file.exists(copy$archive), info = paste("earlier export", earlier))
    }
})

test_that("after an Export button press that failed, a refused copy is said in the page's words", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    dirs <- uxaProject(fixture, norm)
    blocked <- file.path(fixture$paths$source_dir, "filtered_session_summary.txt")
    dir.create(blocked)
    expect_error(suppressWarnings(uxaExport(fixture, norm)))
    copy <- uxaCopy(fixture, dirs)
    expect_match(copy$notes, "the last session export did not finish", fixed = TRUE)
    expect_false(grepl("outputs are pending", copy$notes, fixed = TRUE))
    unlink(blocked, recursive = TRUE)
    copy <- uxaCopy(fixture, dirs)
    expect_null(copy$error)
    expect_identical(copy$ready, "ready")
})

uxaRender <- function(text, envir = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = envir)
    dirs <- NULL
    utils::capture.output(dirs <- suppressMessages(setupDirectories(root, "proteomics", force = TRUE)))
    template <- file.path(dirs$proteomics$base_dir, "scripts", "proteomics", "DIANN_limpa_report.rmd")
    dir.create(dirname(template), recursive = TRUE, showWarnings = FALSE)
    writeLines(text, template)
    config <- omicGuiConfig("proteomics")$summary
    config$report$template <- function(...) "DIANN_limpa_report.rmd"
    uxfGlobalDirs(envir)
    seen <- new.env(parent = emptyenv())
    seen$notes <- character()
    utils::capture.output(suppressWarnings(suppressMessages(renderWorkflowSummaryReport(config, list(), dirs,
        "proteomics", "uxa", notify = function(message, ...) seen$notes <- c(seen$notes, message),
        progress = function(...) NULL, renderFn = function(...) {
            seen$used <- readLines(template)
            template
        }, exportRecordFn = function(...) NULL))))
    seen$folder <- dirname(template)
    seen
}

test_that("a project's template with the withdrawn findings is replaced, kept and said so; any other is left alone", {
    old <- c("My own heading", "- Upregulated processes included cellular stress response")
    seen <- uxaRender(old)
    expect_false(any(grepl("cellular stress response", seen$used)))
    expect_identical(readLines(file.path(seen$folder, "DIANN_limpa_report_earlier.rmd")), old)
    expect_true(any(grepl("Your earlier file is kept as DIANN_limpa_report_earlier.rmd", seen$notes, fixed = TRUE)))

    own <- c("My own heading", "my own text")
    seen <- uxaRender(own)
    expect_identical(seen$used, own)
    expect_identical(list.files(seen$folder), "DIANN_limpa_report.rmd")

    # No packaged template holds a sentence that would get it replaced.
    for (template in list.files(system.file("reports", package = "MultiScholaR"), "[.]rmd$", recursive = TRUE,
        full.names = TRUE, ignore.case = TRUE)) {
        text <- paste(readLines(template, warn = FALSE), collapse = "\n")
        for (sentence in workflowReportWithdrawnSentences()) {
            expect_false(grepl(sentence, text, fixed = TRUE), info = paste(basename(template), sentence))
        }
    }
})

test_that("an enrichment workbook that was not saved and a table that was not read are each said to be so", {
    table <- uxrTable("clusterprofiler", c("alpha process", "beta process"), c(TRUE, TRUE))
    findings <- function(fault) {
        paths <- uxfPaths()
        readr::write_tsv(table, file.path(paths$pathway_dir, "KO_vs_WT_up_enrichment_results.tsv"))
        readr::write_tsv(table, file.path(paths$pathway_dir, "KO_vs_WT_down_enrichment_results.tsv"))
        local({
            if (fault == "table") {
                real <- readr::read_tsv
                testthat::local_mocked_bindings(read_tsv = function(file, ...) if (grepl("_down_", file))
                    stop("cannot read") else real(file, ...), .package = "readr")
            } else {
                real <- openxlsx::saveWorkbook
                testthat::local_mocked_bindings(saveWorkbook = function(wb, file, ...) if (!grepl("enrichment", file))
                    real(wb, file, ...) else if (fault == "error") stop("Permission denied") else warning("not copied"),
                    .package = "openxlsx")
            }
            uxfCopy("proteomics", paths)
        })
        reportEnrichmentFindings(file.path(paths$results_summary_dir, "Publication_tables"))
    }
    for (fault in c("error", "warning")) {
        text <- findings(fault)
        expect_match(text, "could not be saved", fixed = TRUE, info = fault)
        expect_false(grepl("saved no result table", text), info = fault)
    }
    text <- findings("table")
    expect_match(text, "KO\\_vs\\_WT, down-regulated:** the saved result table could not be read", fixed = TRUE)
    expect_match(text, "alpha process", fixed = TRUE)
})

test_that("term names and sources with brackets and colons are plain text in the Word file", {
    skip_if_not(rmarkdown::pandoc_available())
    names <- c("[2Fe-2S] cluster assembly", "[acyl-carrier-protein] S-malonyltransferase activity", "NAD(P)+ binding <x> & y")
    paths <- uxfPaths()
    readr::write_tsv(uxrTable("clusterprofiler", names, rep(TRUE, 3L)),
        file.path(paths$pathway_dir, "KO_vs_WT_up_enrichment_results.tsv"))
    uxfCopy("proteomics", paths)
    folder <- withr::local_tempdir()
    writeLines(c("---", "output: word_document", "---", "", "```{r echo=FALSE, results='asis'}", "cat(findings)", "```"),
        file.path(folder, "a.Rmd"))
    findings <- reportEnrichmentFindings(file.path(paths$results_summary_dir, "Publication_tables"))
    out <- rmarkdown::render(file.path(folder, "a.Rmd"), quiet = TRUE, envir = list2env(list(findings = findings)))
    utils::unzip(out, "word/document.xml", exdir = folder)
    xml <- paste(readLines(file.path(folder, "word", "document.xml"), warn = FALSE, encoding = "UTF-8"), collapse = "")
    expect_false(grepl("<m:oMath", xml, fixed = TRUE))
    expect_false(grepl("<w:hyperlink [^>]*r:id", xml))
    text <- gsub("<[^>]+>", "", gsub("</w:p>", " ", xml, fixed = TRUE))
    text <- gsub("&gt;", ">", gsub("&lt;", "<", text, fixed = TRUE), fixed = TRUE)
    text <- gsub("&amp;", "&", text, fixed = TRUE)
    for (phrase in c(names, "GO:BP, GO:0000001")) expect_true(grepl(phrase, text, fixed = TRUE), info = phrase)
})

test_that("saved tables without names, identifiers or p-values are listed as far as they go", {
    bare <- data.frame(significant = c(TRUE, TRUE), p_value = c(0.01, NA))
    unnamed <- data.frame(significant = TRUE, term_name = "alpha process", term_id = NA_character_, p_value = NA_real_)
    paths <- uxfPaths()
    readr::write_tsv(bare, file.path(paths$pathway_dir, "KO_vs_WT_up_enrichment_results.tsv"))
    readr::write_tsv(unnamed, file.path(paths$pathway_dir, "KO_vs_WT_down_enrichment_results.tsv"))
    uxfCopy("proteomics", paths)
    text <- reportEnrichmentFindings(file.path(paths$results_summary_dir, "Publication_tables"))
    expect_match(text, "2 significant terms. The saved table holds no term name or identifier", fixed = TRUE)
    expect_match(text, "- alpha process (adjusted p-value not recorded)", fixed = TRUE)
})

test_that("a heat map saved by hand is named beside the differential analysis's own (lipidomics, metabolomics)", {
    for (omic in c("lipidomics", "metabolomics")) {
        paths <- uxfPaths()
        openxlsx::write.xlsx(data.frame(id = "a"), file.path(paths$da_output_dir, "de_B-A_long_annot.xlsx"))
        for (folder in c("Heatmap", "Heatmaps")) {
            dir.create(file.path(paths$publication_graphs_dir, folder))
            writeLines(folder, file.path(paths$publication_graphs_dir, folder, "map.png"))
        }
        expect_match(workflowSummaryNotMadeText(paths, omic) %||% "", "saved heat map is not included", fixed = TRUE,
            info = omic)
        unlink(file.path(paths$publication_graphs_dir, "Heatmap"), recursive = TRUE)
        expect_null(workflowSummaryNotMadeText(paths, omic), info = omic)
    }
})

test_that("before a differential analysis no omic's copy lists its figures as failed", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        listed <- uxfCopy(omic, uxfPaths())
        cat("UXA not copied,", omic, ":", paste(listed, collapse = "; "), "\n")
        expect_identical(intersect(listed, c("Interactive Volcano Plots", "Num Sig DA Molecules", "Volcano Plots",
            "Num Sig DE Molecules", "Top DE Genes", "DA Heatmaps", "Interactive Heatmaps")), character(), info = omic)
    }
})

test_that("after a copy that stops, an earlier copy does not stand for it", {
    seen <- uxfShiny()
    uxfGlobalDirs()
    project <- uxfRealProject("report")
    stopCopy <- FALSE
    made <- 0L
    testthat::local_mocked_bindings(RenderReport = function(...) {
            made <<- made + 1L
            NULL
        },
        copyWorkflowSummaryResults = function(...) list(error = if (stopCopy) "no space left on device",
            optional = list(), failed = list()),
        exportWorkflowAnalysisRecordBundle = function(...) NULL, .package = "MultiScholaR")
    utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(mod_omic_summary_server,
        args = list(project_dirs = project, omic_type = "lipidomics", experiment_label = "uxa",
            workflow_data = new.env(parent = emptyenv()), config = omicGuiConfig("lipidomics")$summary), {
            session$setInputs(experiment_label = "uxa", description = "d")
            session$setInputs(copy_to_publication = 1)
            stopCopy <<- TRUE
            session$setInputs(copy_to_publication = 2)
            session$setInputs(generate_report = 1)
        }))))
    expect_identical(made, 0L)
    expect_true(any(grepl("the last copy to the publication directory stopped", seen$notes, fixed = TRUE)))
})

test_that("the note after a save asks for nothing that cannot be done", {
    uxfShiny()
    fixture <- uxfPendingOwner("LFQ")
    note <- protSummaryRefreshArchive(fixture$workflow, fixture$paths$source_dir)
    expect_false(grepl("press 'Export Filtered Data Session'", note, fixed = TRUE))
    expect_match(note, "Import Existing Design", fixed = TRUE)
    fixture <- uxfOwner()
    note <- protSummaryRefreshArchive(fixture$workflow, fixture$paths$source_dir)
    expect_match(note, "'Copy to Publication Directory' makes the session file", fixed = TRUE)
})

test_that("every omic's earlier template with a withdrawn sentence is replaced", {
    for (sentence in workflowReportWithdrawnSentences()) {
        folder <- withr::local_tempdir()
        template <- file.path(folder, "report.rmd")
        writeLines(c("# earlier", sentence), template)
        packaged <- file.path(folder, "packaged.rmd")
        writeLines("# current", packaged)
        expect_true(workflowReportReplaceWithdrawn(template, packaged, function(...) NULL), info = sentence)
        expect_identical(readLines(template), "# current")
        expect_identical(readLines(file.path(folder, "report_earlier.rmd")), c("# earlier", sentence))
        # A second earlier file does not overwrite the first.
        writeLines(c("# mine", sentence), template)
        workflowReportReplaceWithdrawn(template, packaged, function(...) NULL)
        expect_identical(readLines(file.path(folder, "report_earlier.rmd")), c("# earlier", sentence))
        expect_identical(readLines(file.path(folder, "report_earlier_2.rmd")), c("# mine", sentence))
    }
})
