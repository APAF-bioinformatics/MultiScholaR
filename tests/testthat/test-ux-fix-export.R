# The export, summary and copy buttons: the S4 compatibility download works without the test-bench runner and says on
# the page why it failed; "Copy to Publication Directory" names what it could not copy and lists no heat map that was
# never made; a button pressed too early or out of order names the step that is needed.
# The native DIA owner and the runs are test-kit206-prot-norm-export-guard.R's (helper-prot-norm-core.R), copied.

uxfSettings <- list(norm_method = "quantile", ruv_mode = "skip", auto_percentage_min = NULL,
    auto_percentage_max = NULL, separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL,
    ruv_percentage = 50, ruv_k = 1, color_variable = "group", shape_variable = NULL)

uxfOwner <- function(envir = parent.frame()) {
    fixture <- protNormCoreOwner(envir)
    fixture$workflow$contrasts_tbl <- data.frame(contrasts = "grouptreated-groupcontrol")
    fixture
}

uxfNormalise <- function(fixture, norm) {
    args <- list(settings = uxfSettings, workflow = fixture$workflow, norm_data = norm, paths = fixture$paths,
        omic_type = "proteomics", experiment_label = "core", post_qc = function(reference) invisible(NULL),
        ruv_qc = function(reference) invisible(NULL), grouping = function() "group", pre_qc = NULL)
    protNormCoreQuiet(do.call(runDIAReferenceNormalization,
        args[intersect(names(args), names(formals(runDIAReferenceNormalization)))]))
    norm$normalization_complete <- TRUE
}

uxfSkipCorrelation <- function(fixture, norm) {
    protNormCoreQuiet(runDIAReferenceCorrelation(fixture$workflow, norm, fixture$paths, 0.5, TRUE, "proteomics",
        "core", function() NULL, function() list(color_var = "group", shape_var = NULL)))
    norm$correlation_filtering_complete <- TRUE
}

# Shiny's download handler and notifications replaced by records; no test-bench setting.
uxfShiny <- function(envir = parent.frame()) {
    seen <- new.env(parent = emptyenv())
    seen$notes <- character()
    withr::local_envvar(c(MULTISCHOLAR_DIA_DIAGNOSTIC_SECONDS = NA), .local_envir = envir)
    testthat::local_mocked_bindings(
        downloadHandler = function(filename, content, ...) list(filename = filename, content = content),
        showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL,
            type = c("default", "message", "warning", "error"), session = NULL) {
            seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
            invisible("notification")
        }, .package = "shiny", .env = envir)
    seen
}

uxfDownload <- function(fixture, norm, file) {
    handler <- protNormS4DownloadHandler(fixture$workflow, norm, fixture$paths, "proteomics", "core")
    tryCatch({
        protNormCoreQuiet(handler$content(file))
        NULL
    }, error = function(e) e)
}

uxfHead <- function(fixture) {
    list(entity = withDIAStateScope(fixture$manager, function() getDIAStateReference(fixture$manager)$entity_id),
        history = diaStateHistory(fixture$manager))
}

uxfStepText <- paste("Press 'Apply Correlation Filter' or 'Skip the correlation filter (keep all samples)' on the",
    "Normalisation tab first, then export.")

# `copyToResultsSummary` on a project double: its files under `root`, its warnings muffled.
uxfCopy <- function(omic, paths) {
    copy <- copyToResultsSummary
    environment(copy) <- list2env(list(getProjectPaths = function(...) paths), parent = environment(copyToResultsSummary))
    failures <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(
        failures <- copy(omic, "uxf", data.frame(contrasts = "B-A"), data.frame(Sample_ID = "S1"), force = TRUE))))
    vapply(failures, function(failure) failure$display_name, character(1))
}

uxfPaths <- function(env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    paths <- list(results_dir = "results", results_summary_dir = "summary", publication_graphs_dir = "graphs",
        time_dir = "time", qc_dir = "qc", da_output_dir = "da", pathway_dir = "pathway", source_dir = "source",
        feature_qc_dir = "feature_qc")
    paths <- lapply(paths, function(name) file.path(root, name))
    for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    paths
}

test_that("the S4 compatibility download works on an ordinary machine and its file reads back as the current table", {
    seen <- uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    before <- uxfHead(fixture)
    file <- file.path(withr::local_tempdir(), "download.RDS")
    error <- uxfDownload(fixture, norm, file)
    expect_null(error)
    expect_identical(seen$notes, character())
    expect_true(file.exists(file))
    if (file.exists(file)) {
        saved <- readRDS(file)
        expect_true(isS4(saved))
        expect_true(methods::validObject(saved))
        current <- withDIAStateScope(fixture$manager, function() fixture$manager$getState())
        expect_identical(class(saved), class(current))
        expect_equal(as.data.frame(saved@protein_quant_table), as.data.frame(current@protein_quant_table))
        expect_equal(as.data.frame(saved@design_matrix), as.data.frame(current@design_matrix))
    }
    expect_identical(uxfHead(fixture), before)
})

test_that("a failed S4 download says so on the page and leaves the session as it was", {
    seen <- uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    testthat::local_mocked_bindings(exportDIAS4Compatibility = function(manager, path, state_name = NULL) {
        stop("no space left on device")
    }, .package = "MultiScholaR")
    before <- uxfHead(fixture)
    error <- uxfDownload(fixture, norm, file.path(withr::local_tempdir(), "download.RDS"))
    expect_s3_class(error, "error")
    expect_identical(seen$notes, "Error exporting session: no space left on device")
    expect_identical(uxfHead(fixture), before)
})

test_that("an export pressed before the correlation filter, or again after a new normalisation, names the step", {
    seen <- uxfShiny()
    fixture <- uxfOwner()
    norm <- new.env(parent = emptyenv())
    file <- file.path(withr::local_tempdir(), "download.RDS")
    uxfDownload(fixture, norm, file)
    expect_identical(seen$notes, paste("Error exporting session:", uxfStepText))
    expect_false(file.exists(file))

    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    uxfNormalise(fixture, norm)
    seen$notes <- character()
    uxfDownload(fixture, norm, file)
    expect_identical(seen$notes, paste("Error exporting session:", uxfStepText))
    expect_false(file.exists(file))

    notes <- character()
    protNormCoreQuiet(withDIAStateScope(fixture$manager, function() runProtNormExportObserver(uxfSettings,
        fixture$workflow, norm, fixture$paths,
        runExportSessionWorkflowFn = function(workflowData, normData, input, sourceDir) runProtNormExportSessionWorkflow(
            workflowData, normData, input, sourceDir, withProgressFn = function(message, value, expr) force(expr),
            incProgressFn = function(...) NULL),
        handleExportErrorFn = function(e) notes <<- c(notes, conditionMessage(e)),
        messageFn = function(...) invisible(NULL))))
    expect_identical(notes, uxfStepText)
})

# The export as the running app calls it: inside a Shiny session, which its progress bar needs.
uxfExport <- function(fixture, norm) protNormCoreQuiet(shiny::withReactiveDomain(shiny::MockShinySession$new(),
    protNormExportSessionForCopy(uxfSettings, fixture$workflow, norm, fixture$paths)))

# A finished proteomics analysis on which the export button was never pressed, and its publication copy. The bus gets
# the normalisation tab's export as the tab registers it.
uxfFinished <- function(envir = parent.frame()) {
    fixture <- uxfOwner(envir)
    norm <- new.env(parent = emptyenv())
    uxfNormalise(fixture, norm)
    uxfSkipCorrelation(fixture, norm)
    fixture$norm <- norm
    fixture$workflow$export_session_for_copy <- function() uxfExport(fixture, norm)
    fixture
}

uxfSessionCopy <- function(fixture, ensure = TRUE) {
    paths <- uxfPaths(parent.frame())
    paths$source_dir <- fixture$paths$source_dir
    if (ensure) protNormCoreQuiet(protSummaryEnsureSessionFile(fixture$workflow, fixture$paths$source_dir))
    named <- withDIAStateScope(fixture$manager, function() uxfCopy("proteomics", paths))
    list(named = grep("Session file", named, value = TRUE, fixed = TRUE),
        file = file.path(paths$results_summary_dir, "Publication_tables", "filtered_session.msdia.tar"))
}

uxfSessionText <- function(why) sprintf(paste("Session file to reopen this analysis (%s. Press 'Export Filtered Data",
    "Session' on the Normalisation tab, then 'Copy to Publication Directory' again)"), why)

test_that("the copy of a finished analysis makes the session file itself", {
    uxfShiny()
    fixture <- uxfFinished()
    pointer <- file.path(fixture$paths$source_dir, "filtered_session_latest.json")
    expect_false(file.exists(pointer))
    before <- uxfHead(fixture)
    out <- uxfSessionCopy(fixture)
    expect_identical(out$named, character())
    expect_true(file.exists(out$file))
    expect_identical(uxfHead(fixture), before)
    if (file.exists(out$file)) {
        expect_identical(digest::digest(file = out$file, algo = "sha256"), jsonlite::read_json(pointer)$sha256)
    }
})

test_that("an export older than the current table is replaced, or named and not copied", {
    uxfShiny()
    fixture <- uxfFinished()
    pointer <- file.path(fixture$paths$source_dir, "filtered_session_latest.json")
    uxfSessionCopy(fixture)
    first <- jsonlite::read_json(pointer)
    uxfNormalise(fixture, fixture$norm)
    uxfSkipCorrelation(fixture, fixture$norm)

    stale <- uxfSessionCopy(fixture, ensure = FALSE)
    expect_identical(stale$named, uxfSessionText("the last one is older than the current table"))
    expect_false(file.exists(stale$file))

    fresh <- uxfSessionCopy(fixture)
    expect_identical(fresh$named, character())
    expect_true(file.exists(fresh$file))
    expect_false(identical(jsonlite::read_json(pointer)$generation, first$generation))
})

test_that("a session file that cannot be made is named, and the rest is copied", {
    uxfShiny()
    fixture <- uxfFinished()
    fixture$workflow$export_session_for_copy <- function() stop("no space left on device")
    out <- uxfSessionCopy(fixture)
    expect_identical(out$named, uxfSessionText("none could be made"))
    expect_false(file.exists(out$file))
})

test_that("a damaged record of the last export is reported and not overwritten by the copy", {
    uxfShiny()
    fixture <- uxfFinished()
    pointer <- file.path(fixture$paths$source_dir, "filtered_session_latest.json")
    writeLines("{ not json", pointer)
    out <- uxfSessionCopy(fixture)
    expect_identical(out$named, uxfSessionText("the record of the last one cannot be read"))
    expect_false(file.exists(out$file))
    expect_identical(readLines(pointer), "{ not json")

    # The button the message names repairs it.
    protNormCoreQuiet(fixture$workflow$export_session_for_copy())
    repaired <- uxfSessionCopy(fixture)
    expect_identical(repaired$named, character())
    expect_true(file.exists(repaired$file))
})

# Two projects' lipidomics folders, each with a study-parameters file that says which project it is.
uxfProject <- function(name, envir = parent.frame()) {
    paths <- uxfPaths(envir)
    paths$base_dir <- dirname(paths$source_dir)
    writeLines(name, file.path(paths$source_dir, "study_parameters.txt"))
    list(lipidomics = paths)
}

uxfGlobalDirs <- function(envir = parent.frame()) {
    had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)
    old <- if (had) get("project_dirs", envir = .GlobalEnv)
    withr::defer(if (had) assign("project_dirs", old, envir = .GlobalEnv) else if (exists("project_dirs",
        envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv), envir = envir)
}

uxfProjectCopy <- function(projectDirs) {
    config <- omicGuiConfig("lipidomics")$summary
    out <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(out <- copyWorkflowSummaryResults(config, list(
        design_matrix = data.frame(Sample_ID = "S1"), contrasts_tbl = data.frame(contrasts = "B-A")), projectDirs,
        "lipidomics", "uxf", "d", argsSaved = TRUE, notify = function(...) NULL))))
    out
}

uxfCopied <- function(projectDirs) file.path(projectDirs$lipidomics$results_summary_dir, "Study_report",
    "study_parameters.txt")

test_that("an omic added after the first copy can copy", {
    uxfGlobalDirs()
    later <- uxfProject("this project")
    assign("project_dirs", list(proteomics = list()), envir = .GlobalEnv)
    out <- uxfProjectCopy(later)
    expect_null(out$error)
    expect_true(file.exists(uxfCopied(later)))
})

test_that("a second project in one R session copies from and into its own folders", {
    uxfGlobalDirs()
    first <- uxfProject("first project")
    second <- uxfProject("second project")
    assign("project_dirs", first, envir = .GlobalEnv)
    uxfProjectCopy(second)
    expect_false(file.exists(uxfCopied(first)))
    expect_true(file.exists(uxfCopied(second)))
    if (file.exists(uxfCopied(second))) expect_identical(readLines(uxfCopied(second)), "second project")
})

test_that("the report of a second project is rendered from its own folders", {
    uxfGlobalDirs()
    first <- uxfProject("first project")
    second <- uxfProject("second project")
    assign("project_dirs", first, envir = .GlobalEnv)
    config <- omicGuiConfig("lipidomics")$summary
    template <- if (is.function(config$report$template)) config$report$template(list()) else config$report$template
    dir.create(file.path(second$lipidomics$base_dir, "scripts", "lipidomics"), recursive = TRUE)
    writeLines("---", file.path(second$lipidomics$base_dir, "scripts", "lipidomics", template))
    rendered <- NULL
    utils::capture.output(suppressWarnings(suppressMessages(renderWorkflowSummaryReport(config, list(), second,
        "lipidomics", "uxf", notify = function(...) NULL, progress = function(...) NULL,
        renderFn = function(omic_type, ...) {
            rendered <<- getProjectPaths(omic_type)$source_dir
            NULL
        }, exportRecordFn = function(...) NULL))))
    expect_identical(rendered, second$lipidomics$source_dir)
})

# A lipidomics project as the app sets one up, with one result figure that says which project it is from.
uxfRealProject <- function(name, envir = parent.frame()) {
    root <- withr::local_tempdir(pattern = name, .local_envir = envir)
    dirs <- NULL
    utils::capture.output(dirs <- suppressMessages(setupDirectories(root, "lipidomics", force = TRUE)))
    dir.create(file.path(dirs$lipidomics$publication_graphs_dir, "Heatmaps"), recursive = TRUE, showWarnings = FALSE)
    writeLines(name, file.path(dirs$lipidomics$publication_graphs_dir, "Heatmaps", "marker.txt"))
    dirs
}

# The app started and stopped again in this R session.
uxfRunAndStopApp <- function() {
    app <- run_app(onStart = function() later::later(function() shiny::stopApp(), 0.2))
    utils::capture.output(suppressMessages(shiny::runApp(app, launch.browser = FALSE, quiet = TRUE)))
}

# One browser session's Summary & Export tab: Copy to Publication Directory, then Generate Report. Returns the folder
# the report was made from.
uxfSummarySession <- function(projectDirs) {
    rendered <- NULL
    testthat::local_mocked_bindings(RenderReport = function(omic_type, ...) {
        rendered <<- getProjectPaths(omic_type)$source_dir
        NULL
    }, .package = "MultiScholaR")
    workflow <- new.env(parent = emptyenv())
    workflow$design_matrix <- data.frame(Sample_ID = "S1")
    workflow$contrasts_tbl <- data.frame(contrasts = "B-A")
    utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(mod_omic_summary_server,
        args = list(project_dirs = projectDirs, omic_type = "lipidomics", experiment_label = "uxf",
            workflow_data = workflow, config = omicGuiConfig("lipidomics")$summary), {
            session$setInputs(experiment_label = "uxf", description = "d")
            session$setInputs(copy_to_publication = 1)
            session$setInputs(generate_report = 1)
        }))))
    rendered
}

uxfMarker <- function(projectDirs) {
    file <- file.path(projectDirs$lipidomics$results_summary_dir, "Publication_figures", "Heatmaps", "marker.txt")
    if (file.exists(file)) readLines(file) else "nothing copied"
}

test_that("a second project in one running app copies and reports from its own folders", {
    uxfGlobalDirs()
    first <- uxfRealProject("first")
    second <- uxfRealProject("second")
    if (exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv)
    expect_identical(uxfSummarySession(first), first$lipidomics$source_dir)
    expect_identical(uxfMarker(first), "first")
    firstFiles <- list.files(first$lipidomics$results_summary_dir, recursive = TRUE)

    expect_identical(uxfSummarySession(second), second$lipidomics$source_dir)
    expect_identical(uxfMarker(second), "second")
    expect_identical(list.files(first$lipidomics$results_summary_dir, recursive = TRUE), firstFiles)
    expect_identical(uxfMarker(first), "first")
})

test_that("after the app is stopped and run again in one R session, Copy and Report use the new project", {
    uxfGlobalDirs()
    first <- uxfRealProject("first")
    second <- uxfRealProject("second")
    if (exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv)
    uxfRunAndStopApp()
    expect_identical(uxfSummarySession(first), first$lipidomics$source_dir)
    firstFiles <- list.files(first$lipidomics$results_summary_dir, recursive = TRUE)

    uxfRunAndStopApp()
    # Running the app again does not clear the first project's folders from the R session.
    expect_identical(get("project_dirs", envir = .GlobalEnv), first)
    expect_identical(uxfSummarySession(second), second$lipidomics$source_dir)
    expect_identical(uxfMarker(second), "second")
    expect_identical(list.files(first$lipidomics$results_summary_dir, recursive = TRUE), firstFiles)
    expect_identical(uxfMarker(first), "first")
})

test_that("a session file R cannot read is refused in plain words (lipidomics and metabolomics)", {
    root <- withr::local_tempdir()
    writeLines("not a session", file.path(root, "lipid_filtered_session_data_latest.rds"))
    workflow <- omicsTestOwner(experiment_paths = list(source_dir = root), bind = FALSE)
    out <- loadWorkflowOmicsDaSession(list(omic_type = "lipidomics"), workflow, new.env(),
        list(source_dir = root), list(file = "lipid_filtered_session_data_latest.rds"))
    expect_identical(out$status, "error")
    # One refusal for every load of a session file (the session branch's, kept at the merge).
    expect_identical(out$message, trxSessionRefusalTexts("lipidomics")$damaged)
})

test_that("the proteomics copy lists no heat map when none was saved, and copies a saved one", {
    paths <- uxfPaths()
    expect_false("Interactive Heatmaps" %in% uxfCopy("proteomics", paths))
    dir.create(file.path(paths$publication_graphs_dir, "Heatmap"))
    writeLines("x", file.path(paths$publication_graphs_dir, "Heatmap", "prot_B_A_heatmap.png"))
    expect_false("Interactive Heatmaps" %in% uxfCopy("proteomics", paths))
    expect_true(file.exists(file.path(paths$results_summary_dir, "Publication_figures", "Heatmap", "prot_B_A_heatmap.png")))
})

test_that("before a differential analysis its figures are not listed as files that could not be copied", {
    figures <- c("Interactive Volcano Plots", "Num Sig DA Molecules", "Volcano Plots")
    paths <- uxfPaths()
    expect_false(any(figures %in% uxfCopy("proteomics", paths)))
    openxlsx::write.xlsx(data.frame(logFC = 1), file.path(paths$da_output_dir, "de_B-A_long_annot.xlsx"))
    expect_true(all(figures %in% uxfCopy("proteomics", paths)))
})

test_that("lipidomics and metabolomics: a missing heat map is not a failed copy; the page says none is included", {
    for (omic in c("lipidomics", "metabolomics")) {
        paths <- uxfPaths()
        expect_false(any(grepl("Heatmaps", uxfCopy(omic, paths))), info = omic)
        openxlsx::write.xlsx(data.frame(logFC = 1), file.path(paths$da_output_dir,
            "de_posmode_lipids_B-A_long_annot.xlsx"))
        dir.create(file.path(paths$publication_graphs_dir, "Heatmaps"))
        expect_false(any(grepl("Heatmaps", uxfCopy(omic, paths))), info = omic)
        expect_identical(workflowSummaryNotMadeText(paths, omic), "No heat map was saved, so the copy holds none.")
    }
})

test_that("the copy status says what was never made: no differential analysis, or no heat map", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        paths <- uxfPaths()
        expect_identical(workflowSummaryNotMadeText(paths, omic),
            "No differential analysis has been run, so the copy holds no differential results.", info = omic)
        name <- if (omic == "transcriptomics") "de_results_B-A.csv" else "de_B-A_long_annot.xlsx"
        writeLines("x", file.path(paths$da_output_dir, name))
        folder <- switch(omic, proteomics = "Heatmap", transcriptomics = "Heatmap", "Heatmaps")
        expect_identical(workflowSummaryNotMadeText(paths, omic), "No heat map was saved, so the copy holds none.",
            info = omic)
        dir.create(file.path(paths$publication_graphs_dir, folder))
        writeLines("x", file.path(paths$publication_graphs_dir, folder, "map.png"))
        expect_null(workflowSummaryNotMadeText(paths, omic))
    }
})

test_that("a report refused after a stopped copy says why, and a report without an analysis says what it lacks", {
    seen <- uxfShiny()
    uxfGlobalDirs()
    project <- uxfRealProject("report")
    reason <- "the results folder holds files of another analysis"
    stopCopy <- TRUE
    testthat::local_mocked_bindings(RenderReport = function(...) {
            writeLines("report", file.path(project$lipidomics$source_dir, "r.docx"))
            file.path(project$lipidomics$source_dir, "r.docx")
        },
        copyWorkflowSummaryResults = function(...) list(error = if (stopCopy) reason, optional = list(), failed = list()),
        exportWorkflowAnalysisRecordBundle = function(...) NULL, .package = "MultiScholaR")
    utils::capture.output(suppressWarnings(suppressMessages(shiny::testServer(mod_omic_summary_server,
        args = list(project_dirs = project, omic_type = "lipidomics", experiment_label = "uxf",
            workflow_data = new.env(parent = emptyenv()), config = omicGuiConfig("lipidomics")$summary), {
            session$setInputs(experiment_label = "uxf", description = "d")
            session$setInputs(copy_to_publication = 1)
            session$setInputs(generate_report = 1)
            expect_true(paste("The report was not made: the last copy to the publication directory stopped. Reason:",
                paste0(reason, "."), "Then press 'Copy to Publication Directory' again before generating the report.") %in% seen$notes)
            stopCopy <<- FALSE
            session$setInputs(copy_to_publication = 2)
            expect_match(output$copy_status, "No differential analysis has been run", fixed = TRUE)
            session$setInputs(generate_report = 2)
        }))))
    expect_true(paste("The report was made without differential results: no differential analysis has been run.") %in%
        seen$notes)
})

test_that("a settings file that cannot be written is named on the page", {
    paths <- uxfProject("held")
    notes <- character()
    unlink(file.path(paths$lipidomics$source_dir, "study_parameters.txt"))
    dir.create(file.path(paths$lipidomics$source_dir, "study_parameters.txt"))
    utils::capture.output(suppressWarnings(suppressMessages(saveWorkflowSummaryParameters(
        omicGuiConfig("lipidomics")$summary, new.env(), paths, "lipidomics", "uxf", "d",
        notify = function(message, ...) notes <<- c(notes, message), done = function(saved) NULL,
        failed = function(error) NULL,
        # R's message is in the session's language: the file itself is asked whether it can be written.
        createWorkflowArgsFn = function(...) stop("kann Datei nicht oeffnen")))))
    expect_true(paste0("The session could not be saved: the settings file study_parameters.txt in ",
        paths$lipidomics$source_dir, " was not written. If it is open in another program, close it, then press ",
        "'Save Workflow Arguments' again.") %in% notes)
    expect_false("Study parameters saved with warnings" %in% notes)
})

test_that("the proteomics page names what could not be copied instead of saying all was copied", {
    root <- withr::local_tempdir()
    paths <- list(source_dir = file.path(root, "source"))
    dir.create(paths$source_dir)
    had <- exists("project_dirs", envir = .GlobalEnv, inherits = FALSE)
    old <- if (had) get("project_dirs", envir = .GlobalEnv)
    withr::defer(if (had) assign("project_dirs", old, envir = .GlobalEnv) else if (exists("project_dirs",
        envir = .GlobalEnv, inherits = FALSE)) rm("project_dirs", envir = .GlobalEnv))
    config <- omicGuiConfig("proteomics")$summary
    config$copy$gate <- NULL
    notes <- character()
    out <- copyWorkflowSummaryResults(config, list(), list(proteomics = paths), "proteomics", "uxf", "d",
        argsSaved = TRUE, notify = function(message, type, duration) notes <<- c(notes, message),
        copyFn = function(...) list(list(display_name = "Volcano Plots")))
    expect_identical(omicSummaryCopyStatusText(out),
        "Warning: 1 file could not be copied: Volcano Plots. The other files were copied.")
    expect_identical(notes, "The copy is incomplete. 1 file could not be copied: Volcano Plots.")
})

test_that("'Download All Results' pressed before the differential analysis says to run it first", {
    seen <- uxfShiny()
    handler <- omicDaDownloadHandler(function() NULL, "da_lipids_long", list(stem = "x_", extension = "csv"),
        downloadHandlerFactory = function(filename, content) content)
    error <- tryCatch(handler(file.path(withr::local_tempdir(), "x.csv")), error = function(e) e)
    expect_s3_class(error, "shiny.silent.error")
    expect_identical(seen$notes, "There are no results to download yet. Run the differential analysis first.")
})


test_that("a session file is renewed on request, and a renewal that fails leaves the earlier one", {
    uxfShiny()
    fixture <- uxfFinished()
    pointer <- file.path(fixture$paths$source_dir, "filtered_session_latest.json")
    renew <- function() protNormCoreQuiet(protSummaryEnsureSessionFile(fixture$workflow, fixture$paths$source_dir,
        renew = TRUE))
    uxfSessionCopy(fixture)
    first <- jsonlite::read_json(pointer)
    renew()
    second <- jsonlite::read_json(pointer)
    expect_identical(second$generation, first$generation)
    expect_false(identical(second$archive, first$archive))

    fixture$workflow$export_session_for_copy <- function() stop("no space left on device")
    testthat::local_mocked_bindings(protSummaryRefreshArchive = function(...) stop("no space left on device"),
        .package = "MultiScholaR")
    expect_match(renew(), "may still hold the moved files", fixed = TRUE)
    expect_identical(jsonlite::read_json(pointer), second)
    expect_identical(digest::digest(file = file.path(fixture$paths$source_dir, second$archive), algo = "sha256"),
        second$sha256)
})

# A grid of an earlier app run stays in its own time folder; the copy takes this run's folder only.
uxfGrids <- function(project, omic, earlier = list(), now = character()) {
    paths <- project[[1L]]
    paths$qc_dir <- file.path(paths$base_dir, "results", "publication_graphs", "filtering_qc")
    paths$time_dir <- file.path(paths$qc_dir, "20261231_120000")
    for (folder in c(names(earlier), basename(paths$time_dir))) {
        dir.create(file.path(paths$qc_dir, folder), recursive = TRUE, showWarnings = FALSE)
        for (name in if (folder %in% names(earlier)) earlier[[folder]] else now) {
            writeLines("png", file.path(paths$qc_dir, folder, name))
        }
    }
    stats::setNames(list(paths), omic)
}

uxfGridCopy <- function(dirs) {
    omic <- names(dirs)
    seen <- new.env(parent = emptyenv())
    utils::capture.output(suppressWarnings(suppressMessages(seen$out <- copyWorkflowSummaryResults(
        omicGuiConfig(omic)$summary, list(design_matrix = data.frame(Sample_ID = "S1"),
            contrasts_tbl = data.frame(contrasts = "B-A")), dirs, omic, "uxf", "d", argsSaved = TRUE,
        notify = function(message, ...) seen$notes <- c(seen$notes, message)))))
    seen$card <- omicSummaryCopyStatusText(seen$out)
    seen$word <- omicSummaryCopyStatusWord(seen$out)
    seen$grids <- list.files(dirs[[omic]]$results_summary_dir, pattern = "_combined_plots", recursive = TRUE)
    seen
}

test_that("Copy names the grid figures of an earlier app run that it leaves out", {
    uxfGlobalDirs()
    for (omic in c("lipidomics", "metabolomics")) {
        two <- c("3_Duplicates_Resolved_combined_plots.png", "4_QC_Complete_combined_plots.png")
        dirs <- uxfGrids(uxfProject("p"), omic, earlier = list("20261201_090000" = two))
        seen <- uxfGridCopy(dirs)
        folder <- file.path(dirs[[omic]]$qc_dir, "20261201_090000")
        expect_identical(seen$grids, character(), info = omic)
        # the synthetic metabolite folder also lacks files the copy tries, which are said first
        expect_match(seen$card, paste0("2 figures were not copied. They were made in an earlier run of the app, and ",
            "the project does not record whether they belong to this analysis: ", paste(two, collapse = ", "), " in ",
            folder, ". Check that they belong to this analysis before using them. The other files were copied."),
            fixed = TRUE, info = omic)
        if (omic == "lipidomics") expect_identical(seen$word, "Files copied, but 2 not copied")
        expect_true(any(grepl("2 figures were not copied.", seen$notes, fixed = TRUE)),
            info = omic)
    }
})

test_that("Copy does not name a grid figure that this app run made itself, and names none without one", {
    uxfGlobalDirs()
    three <- "3_Duplicates_Resolved_combined_plots.png"
    four <- "4_QC_Complete_combined_plots.png"
    mixed <- uxfGridCopy(uxfGrids(uxfProject("p"), "lipidomics",
        earlier = list("20261201_090000" = c(three, four), "20261202_090000" = four), now = three))
    expect_match(mixed$card, "1 figure was not copied. It was made in an earlier run", fixed = TRUE)
    expect_no_match(mixed$card, three, fixed = TRUE)
    expect_match(mixed$card, paste0(four, " in [^;]*20261201_090000; ", four, " in [^;]*20261202_090000"))
    expect_identical(mixed$word, "Files copied, but 1 not copied")
    expect_identical(mixed$grids, file.path("QC_figures", three))
    own <- uxfGridCopy(uxfGrids(uxfProject("p"), "lipidomics",
        earlier = list("20261201_090000" = c(three, four)), now = c(three, four)))
    expect_identical(own$word, "Files copied")
    expect_no_match(own$card, "not copied", fixed = TRUE)
})
