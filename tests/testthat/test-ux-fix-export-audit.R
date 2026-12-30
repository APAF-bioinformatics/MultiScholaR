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

test_that("before an analysis the copy holds no table of comparisons that were only planned", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    dirs <- uxaProject(fixture, norm)
    result <- uxaCopy(fixture, dirs)
    expect_null(result$error)
    study <- file.path(dirs$proteomics$results_summary_dir, "Study_report")
    expect_true(file.exists(file.path(study, "design_matrix.tab")))
    expect_false(file.exists(file.path(study, "contrasts_tbl.tab")))
    expect_false(grepl("Contrasts Table", result$notes, fixed = TRUE))
})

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
                    real(wb, file, ...) else if (fault == "error") stop("Permission denied") else {
                        warning("not copied")
                        FALSE
                    }, .package = "openxlsx")
            }
            # A failed workbook has no display name, which `uxfCopy`'s return value expects.
            copy <- copyToResultsSummary
            environment(copy) <- list2env(list(getProjectPaths = function(...) paths),
                parent = environment(copyToResultsSummary))
            utils::capture.output(suppressWarnings(suppressMessages(
                copy("proteomics", "uxa", data.frame(contrasts = "B-A"), data.frame(Sample_ID = "S1"), force = TRUE))))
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

test_that("a heat map saved by hand is in the copy, so nothing says it is left out (lipidomics, metabolomics)", {
    for (omic in c("lipidomics", "metabolomics")) {
        paths <- uxfPaths()
        openxlsx::write.xlsx(data.frame(id = "a"), file.path(paths$da_output_dir, "de_B-A_long_annot.xlsx"))
        for (folder in c("Heatmap", "Heatmaps")) {
            dir.create(file.path(paths$publication_graphs_dir, folder))
            writeLines(folder, file.path(paths$publication_graphs_dir, folder, "map.png"))
        }
        expect_null(workflowSummaryNotMadeText(paths, omic), info = omic)
        unlink(file.path(paths$publication_graphs_dir, "Heatmaps"), recursive = TRUE)
        expect_null(workflowSummaryNotMadeText(paths, omic), info = omic)
    }
})

test_that("before a differential analysis no omic's copy lists its figures as failed", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        listed <- uxfCopy(omic, uxfPaths())
        cat("UXA not copied,", omic, ":", paste(listed, collapse = "; "), "\n")
        expect_identical(intersect(listed, c("Interactive Volcano Plots", "Num Sig DA Molecules", "Volcano Plots",
            "Num Sig DE Molecules", "Top DE Genes", "Differential abundance heatmaps", "Interactive Heatmaps")), character(), info = omic)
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

# The application tested as installed: a session file after the project's own later writes, a report without a Save,
# and files held open.

test_that("a session file opens in its own project after Copy, a later Save and a report", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    dirs <- uxaProject(fixture, norm)
    settings <- file.path(fixture$paths$source_dir, "study_parameters.txt")
    unlink(settings)
    copy <- uxaCopy(fixture, dirs)
    expect_null(copy$error)
    archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    expect_length(archive, 1L)
    # What Save writes afterwards, under the same names.
    written <- file.path(fixture$paths$source_dir, c("study_parameters.txt", "filtered_session_summary.txt",
        "analysis_record.json"))
    for (file in written) writeLines(paste("written later:", basename(file)), file)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    opened <- tryCatch({
        imported <- protNormCoreQuiet(openDIANativeSession(archive, fixture$paths$source_dir))
        protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, fixture$paths$source_dir, fixture$paths))
        withr::defer(closeDIAStateAdapter(workflow$state_manager))
        "opened"
    }, error = function(e) cli::ansi_strip(conditionMessage(e)))
    expect_identical(opened, "opened")
    for (file in written) expect_identical(readLines(file), paste("written later:", basename(file)))
})

test_that("a session file made at Copy does not hold the placeholder settings file", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    dirs <- uxaProject(fixture, norm)
    unlink(file.path(fixture$paths$source_dir, "study_parameters.txt"))
    uxaCopy(fixture, dirs)
    archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    folder <- withr::local_tempdir()
    utils::untar(archive, exdir = folder)
    held <- list.files(folder, recursive = TRUE, full.names = TRUE)
    placeholder <- vapply(held, function(file) any(grepl("'Save Workflow Arguments' was not pressed",
        suppressWarnings(readLines(file, n = 10L, warn = FALSE)), useBytes = TRUE)), logical(1))
    expect_false(any(placeholder))
})

test_that("a report made without a Save uses the current analysis, and leaves no record that counts as a Save", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    dirs <- uxaProject(fixture, norm)
    source <- fixture$paths$source_dir
    writeLines(c("Study Parameters", "Note: the settings are not listed here because 'Save Workflow Arguments' was not pressed."),
        file.path(source, "study_parameters.txt"))
    template <- file.path(dirs$proteomics$base_dir, "scripts", "proteomics", "my_report.rmd")
    dir.create(dirname(template), recursive = TRUE, showWarnings = FALSE)
    writeLines("my template", template)
    config <- omicGuiConfig("proteomics")$summary
    config$report$template <- function(...) "my_report.rmd"
    uxfGlobalDirs()
    seen <- new.env(parent = emptyenv())
    utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fixture$manager, function()
        renderWorkflowSummaryReport(config, fixture$workflow, dirs, "proteomics", "uxa", notify = function(...) NULL,
            progress = function(...) NULL, renderFn = function(...) {
                seen$settings <- readLines(file.path(source, "study_parameters.txt"))
                seen$record <- file.exists(file.path(source, "analysis_record.json"))
                template
            }, exportRecordFn = function(...) NULL)))))
    expect_false(any(grepl("could not be saved", seen$settings)))
    expect_true(any(grepl("Workflow", seen$settings)))
    expect_true(isTRUE(seen$record))
    expect_false(file.exists(file.path(source, "analysis_record.json")))
})

test_that("a report that holds a part that failed is not called a success", {
    skip_if_not(rmarkdown::pandoc_available())
    folder <- withr::local_tempdir()
    writeLines(c("---", "output: word_document", "---", "", "Error running Main function: missing value"),
        file.path(folder, "bad.Rmd"))
    rendered <- rmarkdown::render(file.path(folder, "bad.Rmd"), quiet = TRUE)
    config <- omicGuiConfig("proteomics")$summary
    notes <- character()
    out <- NULL
    utils::capture.output(out <- workflowSummaryRenderReport(config, list(), list(), "proteomics", "uxa", "t.rmd",
        "existing", notify = function(message, ...) notes <<- c(notes, message), progress = function(...) NULL,
        renderFn = function(...) rendered, exportRecordFn = function(...) NULL))
    expect_null(out$path)
    expect_false(any(grepl("successfully", notes)))
    expect_true(any(grepl("not complete", notes, fixed = TRUE)))
})

test_that("lipidomics and metabolomics templates without a record of the assays do not fail", {
    for (omic in c("lipidomics", "metabolomics")) {
        template <- system.file("reports", omic, paste0(omic, "_report.rmd"), package = "MultiScholaR")
        lines <- readLines(template, warn = FALSE, encoding = "UTF-8")
        start <- grep("^FormatMethodDetails <- function", lines)
        expect_length(start, 1L)
        end <- start + which(grepl("^```[[:space:]]*$", lines[-seq_len(start)]))[[1L]] - 1L
        env <- new.env(parent = asNamespace("MultiScholaR"))
        for (chunk in grep("^```\\{r", lines)) {
            to <- chunk + which(grepl("^```[[:space:]]*$", lines[-seq_len(chunk)]))[[1L]]
            for (e in parse(text = lines[(chunk + 1L):(to - 1L)], keep.source = FALSE)) {
                if (is.call(e) && identical(e[[1L]], as.name("<-")) && is.call(e[[3L]]) &&
                    identical(e[[3L]][[1L]], as.name("function"))) eval(e, env)
            }
        }
        env$`%||%` <- function(a, b) if (!is.null(a)) a else b
        # The template writes a debug log to a file the whole report sets up.
        env$d66_log <- function(...) invisible(NULL)
        env$params <- list(omic_type = omic)
        text <- tryCatch(paste(env$FormatMethodDetails(list(num_assays = NA)), collapse = " "),
            error = function(e) conditionMessage(e))
        expect_match(text, "The number of assays in the dataset is not recorded.", fixed = TRUE, info = omic)
    }
})

test_that("every file a copy could not write is named with its folder, and nothing says all were copied", {
    real <- openxlsx::saveWorkbook
    testthat::local_mocked_bindings(saveWorkbook = function(wb, file, ...) if (grepl("DA_results", file)) {
        warning("held open")
        FALSE
    } else real(wb, file, ...), .package = "openxlsx")
    paths <- uxfPaths()
    openxlsx::write.xlsx(data.frame(id = "a", logFC = 1), file.path(paths$da_output_dir, "da_B-A_long_annot.xlsx"))
    dir.create(file.path(paths$publication_graphs_dir, "Volcano_Plots"))
    writeLines("v", file.path(paths$publication_graphs_dir, "Volcano_Plots", "plot.png"))
    copy <- copyToResultsSummary
    environment(copy) <- list2env(list(getProjectPaths = function(...) paths), parent = environment(copyToResultsSummary))
    # A folder of the same name stands for a file another program holds.
    held <- file.path(paths$results_summary_dir, "Publication_figures", "Volcano_Plots", "plot.png")
    realCopy <- base::file.copy
    environment(copy)$file.copy <- function(from, to, ...) if (identical(basename(to), "plot.png")) FALSE else
        realCopy(from = from, to = to, ...)
    failures <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(
        failures <- copy("proteomics", "uxa", data.frame(contrasts = "B-A"), data.frame(Sample_ID = "S1"), force = TRUE))))
    saves <- Filter(function(failure) identical(failure$type, "workbook_save"), failures)
    expect_identical(vapply(saves, function(failure) basename(failure$path), ""), "DA_results_proteomics.xlsx")
    text <- omicSummaryNotCopiedText(Filter(function(failure) identical(failure$display_name, "Volcano Plots"), failures))
    expect_match(text, paste("Volcano Plots (plot.png in", dirname(held)), fixed = TRUE)
    notes <- character()
    config <- omicGuiConfig("proteomics")$summary
    config$copy$gate <- NULL
    uxfGlobalDirs()
    utils::capture.output(suppressWarnings(suppressMessages(copyWorkflowSummaryResults(config, list(),
        list(proteomics = paths), "proteomics", "uxa", "d", argsSaved = TRUE,
        notify = function(message, ...) notes <<- c(notes, message), copyFn = function(...) failures))))
    expect_false(any(grepl("Publication files copied", notes, fixed = TRUE)))
})

# The second audit's findings.

uxaNormaliseWith <- function(fixture, norm, method) {
    settings <- uxfSettings
    settings$norm_method <- method
    args <- list(settings = settings, workflow = fixture$workflow, norm_data = norm, paths = fixture$paths,
        omic_type = "proteomics", experiment_label = "core", post_qc = function(reference) invisible(NULL),
        ruv_qc = function(reference) invisible(NULL), grouping = function() "group", pre_qc = NULL)
    protNormCoreQuiet(do.call(runDIAReferenceNormalization,
        args[intersect(names(args), names(formals(runDIAReferenceNormalization)))]))
    norm$normalization_complete <- TRUE
    uxfSkipCorrelation(fixture, norm)
}

# A report as the tab makes it without a Save; `seen` holds the notifications.
uxaReport <- function(fixture, dirs, render = function() NULL) {
    template <- file.path(dirs$proteomics$base_dir, "scripts", "proteomics", "my_report.rmd")
    dir.create(dirname(template), recursive = TRUE, showWarnings = FALSE)
    writeLines("my template", template)
    config <- omicGuiConfig("proteomics")$summary
    config$report$template <- function(...) "my_report.rmd"
    uxfGlobalDirs()
    seen <- new.env(parent = emptyenv())
    seen$notes <- character()
    utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fixture$manager, function()
        renderWorkflowSummaryReport(config, fixture$workflow, dirs, "proteomics", "uxa",
            notify = function(message, ...) seen$notes <- c(seen$notes, message), progress = function(...) NULL,
            renderFn = function(...) {
                render()
                template
            }, exportRecordFn = function(...) NULL)))))
    seen
}

test_that("a healthy enrichment workbook gives no unreadable table; a table that is not in it still does", {
    paths <- uxfPaths()
    readr::write_tsv(uxrTable("clusterprofiler", c("alpha process", "beta process"), c(TRUE, TRUE)),
        file.path(paths$pathway_dir, "B-A_up_enrichment_results.tsv"))
    openxlsx::write.xlsx(data.frame(id = "a", logFC = 1), file.path(paths$da_output_dir, "da_B-A_long_annot.xlsx"))
    uxfCopy("proteomics", paths)
    tables <- file.path(paths$results_summary_dir, "Publication_tables")
    text <- reportEnrichmentFindings(tables)
    expect_match(text, "alpha process", fixed = TRUE)
    expect_false(grepl("could not be read", text, fixed = TRUE))
    expect_false(grepl("direction not recorded", text, fixed = TRUE))
    expect_false(grepl("NA,", text, fixed = TRUE))
    workbook <- file.path(tables, "Pathway_enrichment_results_proteomics.xlsx")
    book <- openxlsx::loadWorkbook(workbook)
    openxlsx::removeWorksheet(book, "Enrich_Sheet1")
    openxlsx::saveWorkbook(book, workbook, overwrite = TRUE)
    text <- reportEnrichmentFindings(tables)
    expect_identical(lengths(regmatches(text, gregexpr("could not be read", text, fixed = TRUE))), 1L)
})

test_that("after a report without a Save, the next Copy does not publish the earlier analysis's settings", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    source <- file.path(fixture$paths$source_dir, "study_parameters.txt")
    unlink(source)
    dirs$proteomics$study_report_dir <- file.path(dirs$proteomics$results_summary_dir, "Study_report")
    published <- file.path(dirs$proteomics$study_report_dir, "study_parameters.txt")
    method <- function(file) any(grepl("quantile", readLines(file, warn = FALSE)))
    # Save was never pressed: no settings file before the report, none after it, also when the report fails
    expect_null(uxaCopy(fixture, dirs)$error)
    expect_false(file.exists(source))
    uxaReport(fixture, dirs)
    expect_true(method(published))
    expect_false(file.exists(source))
    uxaReport(fixture, dirs, render = function() stop("render failed"))
    expect_false(file.exists(source))
    # a settings file that was there is put back as it was
    writeLines("Study Parameters", source)
    uxaReport(fixture, dirs)
    expect_identical(readLines(source), "Study Parameters")
    unlink(source)
    uxaNormaliseWith(fixture, norm, "none")
    expect_null(uxaCopy(fixture, dirs)$error)
    expect_false(file.exists(published) && method(published))
    archives <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    folder <- withr::local_tempdir()
    utils::untar(archives[which.max(file.mtime(archives))], exdir = folder)
    inside <- Filter(function(file) basename(file) == "study_parameters.txt" || any(grepl("^Study Parameters",
        suppressWarnings(readLines(file, n = 5L, warn = FALSE)), useBytes = TRUE)),
        list.files(folder, recursive = TRUE, full.names = TRUE))
    for (file in inside) expect_false(method(file), info = file)
    uxaReport(fixture, dirs)
    expect_false(method(published))
    # Without an earlier file, none is left.
    unlink(source)
    uxaReport(fixture, dirs)
    expect_false(file.exists(source))
})

test_that("a settings file that cannot be written is said at a report without a Save", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    source <- file.path(fixture$paths$source_dir, "study_parameters.txt")
    healthy <- uxaReport(fixture, dirs)
    expect_false(any(grepl("study_parameters.txt", healthy$notes, fixed = TRUE)))
    writeLines(c("Study Parameters", "Workflow Name: EARLIER"), source)
    Sys.chmod(source, "0444")
    withr::defer(Sys.chmod(source, "0644"))
    skip_if(file.access(source, 2L) == 0L, "this user can write a read-only file")
    seen <- uxaReport(fixture, dirs)
    expect_true(any(grepl("The report was not made: the settings file study_parameters.txt in", seen$notes,
        fixed = TRUE)))
    expect_true(any(grepl("EARLIER", readLines(source))))
})

# Open the session file of a project into a new workflow.
uxaOpen <- function(fixture, archive, envir = parent.frame()) {
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    imported <- protNormCoreQuiet(openDIANativeSession(archive, fixture$paths$source_dir))
    view <- protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, fixture$paths$source_dir, fixture$paths))
    withr::defer(closeDIAStateAdapter(workflow$state_manager), envir = envir)
    view
}

test_that("an Open keeps settings and record as a pair and names the files it kept", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    source <- fixture$paths$source_dir
    settings <- file.path(source, "study_parameters.txt")
    record <- file.path(source, "analysis_record.json")
    writeLines("Study Parameters", settings)
    writeLines("{\"steps\": []}", record)
    uxaExport(fixture, norm)
    archive <- list.files(source, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    held <- file.path(withr::local_tempdir(), basename(archive))
    file.copy(archive, held)
    # Nothing differs: nothing to say.
    unlink(c(settings, record))
    view <- uxaOpen(fixture, held)
    expect_true(file.exists(settings) && file.exists(record))
    expect_null(view$kept_files_note)
    for (case in list(list(mine = settings, other = record), list(mine = record, other = settings))) {
        writeLines("Another analysis", case$mine)
        unlink(case$other)
        view <- uxaOpen(fixture, held)
        expect_identical(readLines(case$mine), "Another analysis")
        expect_false(file.exists(case$other), info = basename(case$mine))
        expect_match(view$kept_files_note %||% "", basename(case$mine), fixed = TRUE)
        expect_false(grepl(basename(case$other), view$kept_files_note %||% "", fixed = TRUE))
        unlink(case$mine)
    }
})

test_that("with a workbook that failed, the other files that were not copied are named too", {
    failures <- list(list(type = "workbook_save", path = file.path("t", "DA_results_proteomics.xlsx"), error = "held open"),
        list(display_name = "Volcano Plots", source = "x"))
    config <- omicGuiConfig("proteomics")$summary
    config$copy$gate <- NULL
    notes <- character()
    out <- NULL
    uxfGlobalDirs()
    utils::capture.output(suppressWarnings(suppressMessages(out <- copyWorkflowSummaryResults(config, list(),
        list(proteomics = uxfPaths()), "proteomics", "uxa", "d", argsSaved = TRUE,
        notify = function(message, ...) notes <<- c(notes, message), copyFn = function(...) failures))))
    for (text in list(paste(notes, collapse = " "), omicSummaryCopyStatusText(out))) {
        expect_match(text, "DA_results_proteomics.xlsx", fixed = TRUE)
        expect_match(text, "Volcano Plots", fixed = TRUE)
    }
    alone <- omicSummaryCopyStatusText(list(failed = failures[1L], optional = list()))
    expect_false(grepl("could not be copied", alone, fixed = TRUE))
})

test_that("a Copy whose session file cannot be published leaves no extra archive", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    dirs <- uxaProject(fixture, norm)
    source <- fixture$paths$source_dir
    uxaExport(fixture, norm)
    uxaNormaliseWith(fixture, norm, "none")
    archives <- function() sort(list.files(source, pattern = "[.]msdia[.]tar$|^native_export_complete_"))
    before <- archives()
    testthat::local_mocked_bindings(workflowExportBoundary = function(name, ...) {
        if (identical(name, "before_native_latest_publication")) stop("the pointer file is locked")
        invisible(NULL)
    }, .package = "MultiScholaR")
    copy <- uxaCopy(fixture, dirs)
    expect_null(copy$error)
    expect_identical(archives(), before)
})

# The installed application's findings on a reopened session and on what the page says.

test_that("a session file brings back the tracked counts, and study_parameters.txt states the table's", {
    uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxaNormaliseWith(fixture, norm, "quantile")
    fixture$workflow$protein_counts <- list(after_qc_filtering = 40L, after_ruv_filtering = 39L, final_for_de = 38L)
    uxaExport(fixture, norm)
    archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    imported <- protNormCoreQuiet(openDIANativeSession(archive, fixture$paths$source_dir))
    protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, fixture$paths$source_dir, fixture$paths))
    withr::defer(closeDIAStateAdapter(workflow$state_manager))
    expect_identical(workflow$protein_counts, fixture$workflow$protein_counts)
    # The writer states the analysed table's count, not the tracked 38.
    loaded <- withDIAStateScope(workflow$state_manager, function()
        readDIAStateMetadata(workflow$state_manager)$data$metadata$proteins)
    out <- withr::local_tempdir()
    utils::capture.output(createWorkflowArgsFromConfig("probe", source_dir_path = out, workflow_data = workflow,
        omic_type = "proteomics"))
    written <- readLines(file.path(out, "study_parameters.txt"))
    expect_identical(grep("Final proteins", written, value = TRUE), paste("* Final proteins for DE analysis:", loaded))
})

test_that("with Save never pressed, neither Copy nor the report says the arguments were saved", {
    uxfShiny()
    uxfGlobalDirs()
    project <- uxfRealProject("report")
    report <- withr::local_tempfile(fileext = ".docx")
    writeLines("r", report)
    testthat::local_mocked_bindings(copyWorkflowSummaryResults = function(...) list(fallbackWritten = TRUE,
            error = NULL, optional = list(), failed = list()),
        renderWorkflowSummaryReport = function(...) list(path = report), .package = "MultiScholaR")
    utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(mod_omic_summary_server,
        args = list(project_dirs = project, omic_type = "lipidomics", experiment_label = "uxa",
            workflow_data = new.env(parent = emptyenv()), config = omicGuiConfig("lipidomics")$summary), {
            session$setInputs(experiment_label = "uxa", description = "d")
            session$setInputs(copy_to_publication = 1)
            expect_false(grepl("Settings saved", output$session_summary, fixed = TRUE))
            expect_match(output$session_summary, "Settings not saved", fixed = TRUE)
            expect_false(isTRUE(session$returned$workflow_args_saved))
        }))))
    # The report step is run on its own: the mock session cannot define the download it offers.
    testthat::local_mocked_bindings(renderText = function(expr, ...) expr, outputOptions = function(...) invisible(NULL),
        downloadHandler = function(...) NULL, showNotification = function(...) invisible(NULL), .package = "shiny")
    output <- new.env(parent = emptyenv())
    omicSummaryReport(output, list(workflow_args_saved = FALSE, files_copied = TRUE), "uxa", "d", project,
        "lipidomics", new.env(parent = emptyenv()), omicGuiConfig("lipidomics")$summary)
    expect_false(grepl("Settings saved", output$session_summary, fixed = TRUE))
    expect_match(output$session_summary, "Settings not saved", fixed = TRUE)
    expect_match(output$session_summary, "Report generated", fixed = TRUE)
})

test_that("the RUVIII figure is missing only when the export that makes it was run", {
    failures <- list(list(display_name = "RUVIII Before and After .png"),
        list(display_name = "RUVIII Before and After .pdf"), list(display_name = "Volcano Plots"))
    names_of <- function(x) vapply(x, `[[`, "", "display_name")
    manager <- list(.context = list(snapshot = list(exports = list())))
    testthat::local_mocked_bindings(usesWorkflowReferenceStates = function(...) TRUE,
        trxSummaryIntegrationRequires = function(...) "trx_ruviii_export",
        workflowRecordExportIsCurrent = function(snapshot, export) isTRUE(export$current), .package = "MultiScholaR")
    due <- function(manager) names_of(workflowSummaryDueFailures(failures, list(state_manager = manager), "transcriptomics"))
    expect_identical(due(manager), "Volcano Plots")
    manager$.context$snapshot$exports$trx_ruviii_export <- list(current = TRUE)
    expect_identical(due(manager), names_of(failures))
    testthat::local_mocked_bindings(trxSummaryIntegrationRequires = function(...) NULL, .package = "MultiScholaR")
    expect_identical(due(manager), "Volcano Plots")
})

test_that("E1: the same differential analysis run again after reopening a session is still the saved analysis", {
    helpers <- new.env(parent = environment())
    for (e in parse(testthat::test_path("test-kit243-summary-current-outputs.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, helpers)
    }
    testthat::local_mocked_bindings(showNotification = function(...) invisible(NULL), .package = "shiny")
    fixture <- helpers$k212Prot()
    helpers$k212ProtDa(fixture)
    record <- function(manager) withWorkflowStateScope(manager, function() buildWorkflowAnalysisRecord(manager))
    saved <- record(fixture$manager)
    helpers$k212Export(fixture, fixture$norm)
    archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    again <- helpers$k212Reopen(archive[[length(archive)]])
    again$paths[c("da_output_dir", "publication_graphs_dir")] <- fixture$paths[c("da_output_dir", "publication_graphs_dir")]
    again$workflow$contrasts_tbl <- fixture$workflow$contrasts_tbl
    helpers$k212ProtDa(again)
    current <- record(again$manager)
    expect_identical(current$analyses$differential_abundance$model, saved$analyses$differential_abundance$model)
    expect_identical(workflowSummarySaveIdentity(current), workflowSummarySaveIdentity(saved))
})
