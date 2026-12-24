# Audit probes of ux-fix-export-1224 (audit-export-1224 only; never merged). Run on the branch, on its base and on the
# branch without the design-folder part. Lines starting AUD are the evidence.
for (file in c("test-ux-fix-export.R", "test-ux-fix-report-enrichment.R")) for (e in parse(testthat::test_path(file))) {
    if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
}
aud <- function(...) cat("AUD", ..., "\n")
# uxfCopy without its assumption that every failure record has a display name.
audFail <- uxfCopy
body(audFail)[[length(body(audFail))]] <- quote(vapply(failures, function(failure)
    paste(c(failure$display_name, failure$type, failure$error)[1L]), character(1)))
audHas <- function(name) exists(name, envir = asNamespace("MultiScholaR"), inherits = FALSE)

# The whole project of a fixture, with the tab's own export registered as the running tab registers it.
audProject <- function(fixture, norm, envir = parent.frame()) {
    paths <- uxfPaths(envir)
    paths$base_dir <- fixture$root
    paths$source_dir <- fixture$paths$source_dir
    paths$feature_qc_dir <- paths$protein_qc_dir <- fixture$paths$protein_qc_dir
    writeLines("Study Parameters", file.path(paths$source_dir, "study_parameters.txt"))
    fixture$workflow$export_session_for_copy <- if (audHas("protNormExportSessionForCopy")) function() uxfExport(fixture, norm)
    list(proteomics = paths)
}
# The Copy button's own function, with its gate, in the owner's scope.
audCopy <- function(fixture, dirs, label = "") {
    uxfGlobalDirs()
    if (exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv)
    notes <- character()
    out <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(fixture$manager, function() {
        out <<- copyWorkflowSummaryResults(omicGuiConfig("proteomics")$summary, fixture$workflow, dirs, "proteomics", "aud",
            "d", argsSaved = TRUE, notify = function(message, type, duration) notes <<- c(notes, message))
    }))))
    archive <- file.path(dirs$proteomics$results_summary_dir, "Publication_tables", "filtered_session.msdia.tar")
    ready <- tryCatch({ assertDIAExportReady(fixture$manager); "ready" }, error = function(e) cli::ansi_strip(conditionMessage(e)))
    aud(label, "| error:", if (is.null(out$error)) "none" else cli::ansi_strip(out$error), "| notes:", paste(notes, collapse = " || "),
        "| session copied:", file.exists(archive), "| export pending:", !is.null(fixture$manager$.context$export_pending),
        "| Run's first check:", ready)
    invisible(list(out = out, notes = notes, archive = archive, ready = ready))
}
audFinished <- function(envir = parent.frame()) {
    fixture <- uxfOwner(envir)
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    fixture$norm <- norm
    fixture
}
# The session export button's workflow (the same function on every commit).
audExport <- function(fixture, norm = fixture$norm) tryCatch({
    protNormCoreQuiet(shiny::withReactiveDomain(shiny::MockShinySession$new(), withDIAStateScope(fixture$manager, function()
        runProtNormExportSessionWorkflow(workflowData = fixture$workflow, normData = norm, input = uxfSettings,
            sourceDir = fixture$paths$source_dir))))
    "exported"
}, error = function(e) cli::ansi_strip(conditionMessage(e)))

test_that("AUD-1 Copy pressed twice", {
    uxfShiny()
    fixture <- audFinished()
    dirs <- audProject(fixture, fixture$norm)
    before <- uxfHead(fixture)
    one <- audCopy(fixture, dirs, "1 first press")
    pointer <- file.path(fixture$paths$source_dir, "filtered_session_latest.json")
    first <- if (file.exists(pointer)) jsonlite::read_json(pointer)$request_id
    two <- audCopy(fixture, dirs, "1 second press")
    aud("1 archives in the project:", length(list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$")),
        "same request:", identical(first, if (file.exists(pointer)) jsonlite::read_json(pointer)$request_id),
        "head unchanged:", identical(before, uxfHead(fixture)))
    succeed()
})

test_that("AUD-2 undo of the correlation filter, then Copy; with and without an earlier export", {
    uxfShiny()
    for (earlier in c(FALSE, TRUE)) {
        fixture <- audFinished()
        dirs <- audProject(fixture, fixture$norm)
        if (earlier) aud("2 export:", audExport(fixture))
        protNormCoreQuiet(withDIAStateScope(fixture$manager, function() fixture$manager$revertToState("normalized")))
        aud("2 head after undo:", fixture$manager$current_state)
        audCopy(fixture, dirs, paste("2 undo then copy, earlier export", earlier))
    }
    succeed()
})

test_that("AUD-3 a file of the session export that cannot be written, at Copy", {
    uxfShiny()
    for (earlier in c(FALSE, TRUE)) {
        fixture <- audFinished()
        dirs <- audProject(fixture, fixture$norm)
        blocked <- file.path(fixture$paths$source_dir, "filtered_session_summary.txt")
        if (earlier) {
            aud("3 export:", audExport(fixture))
            # The table is made again, so that the export on disk is older than the table.
            uxfNormalise(fixture, fixture$norm)
            uxfSkipCorrelation(fixture, fixture$norm)
        }
        unlink(blocked)
        dir.create(blocked)
        first <- audCopy(fixture, dirs, paste("3 unwritable file, earlier export", earlier))
        second <- audCopy(fixture, dirs, paste("3 again, earlier export", earlier))
        unlink(blocked, recursive = TRUE)
        audCopy(fixture, dirs, paste("3 file writable again, earlier export", earlier))
        aud("3 export button after it:", audExport(fixture))
        audCopy(fixture, dirs, paste("3 after the export button, earlier export", earlier))
        expect_null(first$out$error, info = paste("earlier export", earlier))
        expect_identical(first$ready, "ready", info = paste("earlier export", earlier))
    }
})

test_that("AUD-4 a project from a saved design folder: Copy, the export button, Copy", {
    uxfShiny()
    fixture <- uxfPendingOwner("LFQ")
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    dirs <- audProject(fixture, norm)
    audCopy(fixture, dirs, "4 folder project, export never pressed")
    aud("4 export button:", audExport(fixture, norm))
    audCopy(fixture, dirs, "4 folder project, export pressed")
    succeed()
})

test_that("AUD-5 a session opened again in a new project, then Copy without the export", {
    uxfShiny()
    fixture <- audFinished()
    aud("5 export:", audExport(fixture))
    archive <- list.files(fixture$paths$source_dir, pattern = "[.]msdia[.]tar$", full.names = TRUE)
    root <- withr::local_tempdir()
    paths <- lapply(fixture$paths, function(path) sub(fixture$root, root, path, fixed = TRUE))
    for (path in unlist(paths)) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    session <- new.env(parent = emptyenv())
    session$userData <- new.env(parent = emptyenv())
    session$onFlush <- session$onFlushed <- session$onSessionEnded <- function(...) function() invisible(NULL)
    workflow <- new.env(parent = emptyenv())
    workflow$state_manager <- WorkflowState$new(audit_enabled = FALSE)
    imported <- protNormCoreQuiet(openDIANativeSession(archive, paths$source_dir))
    view <- protNormCoreQuiet(adoptDIANativeSession(imported, workflow, session, paths$source_dir, paths))
    withr::defer(closeDIAStateAdapter(workflow$state_manager))
    for (field in c("contrasts_tbl", "design_matrix", "config_list")) workflow[[field]] <- view[[field]]
    norm <- new.env(parent = emptyenv())
    norm$plot_refresh_trigger <- 0L
    testthat::local_mocked_bindings(updateSelectInput = function(...) invisible(NULL), .package = "shiny")
    protNormCoreQuiet(restoreProtNormTabState(NULL, workflow, norm))
    opened <- list(root = root, paths = paths, workflow = workflow, manager = workflow$state_manager)
    audCopy(opened, audProject(opened, norm), "5 reopened session")
    succeed()
})

test_that("AUD-6 the report of a project that already holds the earlier template", {
    root <- withr::local_tempdir()
    dirs <- NULL
    utils::capture.output(dirs <- suppressMessages(setupDirectories(root, "proteomics", force = TRUE)))
    template <- file.path(dirs$proteomics$base_dir, "scripts", "proteomics", "DIANN_limpa_report.rmd")
    dir.create(dirname(template), recursive = TRUE, showWarnings = FALSE)
    writeLines("- Upregulated processes included cellular stress response", template)
    config <- omicGuiConfig("proteomics")$summary
    config$report$template <- function(...) "DIANN_limpa_report.rmd"
    uxfGlobalDirs()
    used <- NULL
    out <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(out <- renderWorkflowSummaryReport(config, list(), dirs,
        "proteomics", "aud", notify = function(...) NULL, progress = function(...) NULL, renderFn = function(...) {
            used <<- readLines(template)
            template
        }, exportRecordFn = function(...) NULL))))
    aud("6 template source:", out$templateSource, "| rendered text:", used)
    expect_false(any(grepl("cellular stress response", used)))
})

test_that("AUD-7 an enrichment whose workbook could not be saved, or whose table could not be read", {
    skip_if_not(audHas("reportEnrichmentFindings"))
    table <- uxrTable("clusterprofiler", c("alpha process", "beta process"), c(TRUE, TRUE))
    for (fault in c("workbook", "table")) {
        paths <- uxfPaths()
        readr::write_tsv(table, file.path(paths$pathway_dir, "KO_vs_WT_up_enrichment_results.tsv"))
        readr::write_tsv(table, file.path(paths$pathway_dir, "KO_vs_WT_down_enrichment_results.tsv"))
        local({
            if (fault == "workbook") {
                real <- openxlsx::saveWorkbook
                testthat::local_mocked_bindings(saveWorkbook = function(wb, file, ...) if (grepl("enrichment", file))
                    stop("Permission denied") else real(wb, file, ...), .package = "openxlsx")
            } else {
                real <- readr::read_tsv
                testthat::local_mocked_bindings(read_tsv = function(file, ...) if (grepl("_down_", file))
                    stop("cannot read") else real(file, ...), .package = "readr")
            }
            aud("7", fault, "| not copied:", paste(audFail("proteomics", paths), collapse = "; "))
        })
        text <- reportEnrichmentFindings(file.path(paths$results_summary_dir, "Publication_tables"))
        aud("7", fault, "|", gsub("\n+", " / ", text))
        if (fault == "workbook") expect_false(grepl("saved no result table", text))
        if (fault == "table") expect_true(grepl("KO\\\\_vs\\\\_WT, down", text))
    }
})

test_that("AUD-8 term names with square brackets, as the Gene Ontology has them, in the Word report", {
    skip_if_not(audHas("reportEnrichmentFindings"))
    names <- c("[2Fe-2S] cluster assembly", "[acyl-carrier-protein] S-malonyltransferase activity", "NAD(P)+ binding <x>")
    text <- uxrReport("DIANN_limpa_report.rmd", "clusterprofiler", list(KO_vs_WT_up = uxrTable("clusterprofiler", names, TRUE)))
    at <- regexpr("significant terms shown", text, fixed = TRUE)
    aud("8", substr(text, at - 40, at + 420))
    for (name in names[1:2]) expect_true(uxrHas(text, name), info = name)
})

test_that("AUD-9 lipidomics: a heat map saved by hand beside the analysis's own", {
    skip_if_not(audHas("workflowSummaryNotMadeText"))
    paths <- uxfPaths()
    openxlsx::write.xlsx(data.frame(id = "a", logFC = 1), file.path(paths$da_output_dir, "de_posmode_lipids_B-A_long_annot.xlsx"))
    for (folder in c("Heatmap", "Heatmaps")) {
        dir.create(file.path(paths$publication_graphs_dir, folder))
        writeLines(folder, file.path(paths$publication_graphs_dir, folder, "map.png"))
    }
    aud("9 not copied:", paste(audFail("lipidomics", paths), collapse = "; "))
    copied <- list.files(file.path(paths$results_summary_dir, "Publication_figures"), recursive = TRUE)
    text <- workflowSummaryNotMadeText(paths, "lipidomics")
    aud("9 copied:", paste(copied, collapse = ", "), "| page adds:", if (is.null(text)) "nothing" else text)
    expect_false(is.null(text))
})

test_that("AUD-10 lipidomics before a differential analysis", {
    aud("10 not copied:", paste(uxfCopy("lipidomics", uxfPaths()), collapse = "; "))
    aud("10 metabolomics:", paste(uxfCopy("metabolomics", uxfPaths()), collapse = "; "))
    aud("10 transcriptomics:", paste(uxfCopy("transcriptomics", uxfPaths()), collapse = "; "))
    aud("10 proteomics:", paste(uxfCopy("proteomics", uxfPaths()), collapse = "; "))
    succeed()
})

test_that("AUD-11 the publication copy's files by content", {
    withr::local_seed(1L)
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        paths <- uxfPaths()
        value <- data.frame(id = letters[1:9], logFC = stats::rnorm(9), p = stats::runif(9))
        openxlsx::write.xlsx(value, file.path(paths$da_output_dir, "de_B-A_long_annot.xlsx"))
        utils::write.csv(value, file.path(paths$da_output_dir, "de_results_B-A.csv"), row.names = FALSE)
        for (name in c("Heatmap", "Heatmaps", "Volcano_Plots", "Interactive_Volcano_Plots", "NumSigDaMolecules", "NumSigDeMolecules")) {
            dir.create(file.path(paths$publication_graphs_dir, name))
            writeLines(name, file.path(paths$publication_graphs_dir, name, "x_num_sig_da_molecules.tab"))
        }
        for (name in c("ruv_normalised_results_cln_with_replicates", "ruv_normalised_results")) {
            readr::write_tsv(value, file.path(paths$feature_qc_dir, paste0(name, ".tsv")))
            saveRDS(value, file.path(paths$feature_qc_dir, paste0(name, ".RDS")))
        }
        writeLines("s", file.path(paths$source_dir, "study_parameters.txt"))
        readr::write_tsv(uxrTable("clusterprofiler", c("a", "b"), TRUE), file.path(paths$pathway_dir, "B-A_up_enrichment_results.tsv"))
        uxfCopy(omic, paths)
        files <- list.files(paths$results_summary_dir, recursive = TRUE)
        for (file in files) {
            full <- file.path(paths$results_summary_dir, file)
            hash <- if (grepl("xlsx$", file)) digest::digest(lapply(openxlsx::getSheetNames(full), function(s)
                openxlsx::read.xlsx(full, sheet = s))) else unname(tools::md5sum(full))
            aud("HASH", omic, file, hash)
        }
    }
    succeed()
})

test_that("AUD-12 a copy that works, then a copy that stops, then Generate Report", {
    seen <- uxfShiny()
    uxfGlobalDirs()
    project <- uxfRealProject("report")
    stopCopy <- FALSE
    made <- 0L
    testthat::local_mocked_bindings(RenderReport = function(...) {
            made <<- made + 1L
            writeLines("report", file.path(project$lipidomics$source_dir, "r.docx"))
            file.path(project$lipidomics$source_dir, "r.docx")
        },
        copyWorkflowSummaryResults = function(...) list(error = if (stopCopy) "no space left on device", optional = list(), failed = list()),
        exportWorkflowAnalysisRecordBundle = function(...) NULL, .package = "MultiScholaR")
    utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(mod_omic_summary_server,
        args = list(project_dirs = project, omic_type = "lipidomics", experiment_label = "uxf",
            workflow_data = new.env(parent = emptyenv()), config = omicGuiConfig("lipidomics")$summary), {
            session$setInputs(experiment_label = "uxf", description = "d")
            session$setInputs(copy_to_publication = 1)
            stopCopy <<- TRUE
            session$setInputs(copy_to_publication = 2)
            session$setInputs(generate_report = 1)
        }))))
    aud("12 reports made after the stopped copy:", made, "| notes:", paste(seen$notes, collapse = " || "))
    expect_identical(made, 0L)
})
