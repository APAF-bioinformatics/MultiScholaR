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
    "Normalization tab first, then export.")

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

test_that("copying before any session was exported names the button to press", {
    root <- withr::local_tempdir()
    error <- tryCatch(copyDIANativeSessionArtifact(root, file.path(root, "filtered_session.msdia.tar")),
        error = function(e) e)
    expect_identical(conditionMessage(error), paste("Nothing was copied: this project has no exported session yet. On the",
        "Normalization tab, press 'Export Filtered Data Session', then press 'Copy to Publication Directory' again."))
})

test_that("a session file R cannot read is refused in plain words (lipidomics and metabolomics)", {
    root <- withr::local_tempdir()
    writeLines("not a session", file.path(root, "lipid_filtered_session_data_latest.rds"))
    out <- loadWorkflowOmicsDaSession(list(omic_type = "lipidomics"), list(state_manager = NULL), new.env(),
        list(source_dir = root), list(file = "lipid_filtered_session_data_latest.rds"))
    expect_identical(out$status, "error")
    expect_identical(out$message, paste("the saved session file could not be read. On the Normalization tab, press",
        "'Export Normalized Data' again, then load it."))
})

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

test_that("the proteomics copy lists no heat map when none was saved, and copies a saved one", {
    paths <- uxfPaths()
    expect_false("Interactive Heatmaps" %in% uxfCopy("proteomics", paths))
    dir.create(file.path(paths$publication_graphs_dir, "Heatmap"))
    writeLines("x", file.path(paths$publication_graphs_dir, "Heatmap", "prot_B_A_heatmap.png"))
    expect_false("Interactive Heatmaps" %in% uxfCopy("proteomics", paths))
    expect_true(file.exists(file.path(paths$results_summary_dir, "Publication_figures", "Heatmap", "prot_B_A_heatmap.png")))
})

test_that("lipidomics and metabolomics: no heat map is listed before an analysis; an analysis without one is named", {
    for (omic in c("lipidomics", "metabolomics")) {
        paths <- uxfPaths()
        expect_false(any(grepl("Heatmaps", uxfCopy(omic, paths))), info = omic)
        openxlsx::write.xlsx(data.frame(logFC = 1), file.path(paths$da_output_dir,
            "de_posmode_lipids_B-A_long_annot.xlsx"))
        dir.create(file.path(paths$publication_graphs_dir, "Heatmaps"))
        expect_true("DA Heatmaps (the differential analysis made none)" %in% uxfCopy(omic, paths), info = omic)
    }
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
        "1 file could not be copied: Volcano Plots. The other files were copied. [WARNING]")
    expect_identical(notes, "Publication files copied. 1 file could not be copied: Volcano Plots.")
})

test_that("'Download All Results' pressed before the differential analysis says to run it first", {
    seen <- uxfShiny()
    handler <- omicDaDownloadHandler(function() NULL, "da_lipids_long", list(stem = "x_", extension = "csv"),
        downloadHandlerFactory = function(filename, content) content)
    error <- tryCatch(handler(file.path(withr::local_tempdir(), "x.csv")), error = function(e) e)
    expect_s3_class(error, "shiny.silent.error")
    expect_identical(seen$notes, "There are no results to download yet. Run the differential analysis first.")
})
