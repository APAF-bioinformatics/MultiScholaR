# Re-audit of the undo lane (2026-12-25): a refused import keeps the project (H-A), a re-saved or replaced design and an
# Undo leave no earlier result, figure or setting on a page (H-B, H-C, lows), and config.ini keeps its sections.

# A file no reader can read.
unreadable1224 <- function(envir = parent.frame()) {
    path <- withr::local_tempfile(fileext = ".tsv", .local_envir = envir)
    writeBin(as.raw(c(0L, 255L, 1L, 254L, rep(c(7L, 0L, 200L), 200L))), path)
    path
}

# The import tab with the real reader; only what draws on the page is left out.
importServer1224 <- function(workflow, ev, root, format, search, fasta, seams = list()) {
    function(input, output, session) {
        local_data <- createProtImportLocalData()
        ev$local <- local_data
        arguments <- list(input = input, output = output, session = session, workflowData = workflow,
            localData = local_data, experimentPaths = list(source_dir = root), useShinyFiles = FALSE,
            searchResultsPathReactive = function() search, fastaPathReactive = function() fasta,
            activeFormatReactive = function() format, runFormatDetectionFn = function(...) NULL,
            toggleMixedSpeciesInputsFn = function(...) NULL, updateStatusFn = function(...) NULL,
            showNotificationFn = function(...) NULL, logInfo = function(...) NULL, logWarn = function(...) NULL,
            logError = function(...) NULL, messageFn = function(...) NULL)
        do.call(registerProtImportObservers, utils::modifyList(arguments, seams))
    }
}

# An on-disk owner bound to the route of a format's first import, as the app's is.
owner1224 <- function(format, root) {
    type <- workflowTypeForImportFormat(format)
    newDIAStateAdapter(newWorkflowEntityStore(root, workflowNativeStoreLabel(format, type), type),
        WorkflowState$new(audit_enabled = FALSE))
}

heldBus1224 <- function(manager) {
    shiny::reactiveValues(state_manager = manager, data_tbl = data.frame(Run = "a", value = 1), data_cln = data.frame(x = 1),
        data_format = "diann", data_type = "peptide", column_mapping = list(run_col = "Run"),
        fasta_file_path = "old.fasta", aa_seq_tbl_final = data.frame(acc = "P1"), config_list = list(section = list(a = 1)),
        design_matrix = data.frame(Run = c("a", "b"), group = c("g1", "g2")), contrasts_tbl = data.frame(c = "g1-g2"),
        processing_log = list(setup_import = list(n_rows = 1L)), taxon_id = 9606, organism_name = "Homo sapiens",
        tab_status = list(setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete"))
}

kept1224 <- function(workflow) {
    values <- shiny::isolate(shiny::reactiveValuesToList(workflow))
    # `page_states` is what each page last showed (for the next line), not part of the project.
    values <- values[setdiff(names(values), c("state_manager", "state_update_trigger", "import_restored", "page_states"))]
    values <- values[!vapply(values, is.null, logical(1))]
    values[sort(names(values))]
}

test_that("H-A: an unreadable file leaves the open project as it was, for every proteomics format", {
    for (format in c("diann", "spectronaut", "fragpipe", "maxquant", "pd_tmt")) {
        root <- withr::local_tempdir()
        manager <- owner1224(format, root)
        workflow <- heldBus1224(manager)
        before <- kept1224(workflow)
        record <- manager$.context$snapshot
        ev <- new.env()
        shiny::testServer(importServer1224(workflow, ev, root, format, unreadable1224(), "none.fasta"), {
            session$setInputs(sanitize_names = TRUE, organism_name = "Homo sapiens", taxon_id = 9606,
                mixed_species_fasta = FALSE, process_data = 1L)
            session$setInputs(reimport_confirm = 1L)
            expect_match(ev$local$import_error, "Your earlier import is unchanged.", fixed = TRUE, info = format)
        })
        expect_identical(kept1224(workflow), before, info = format)
        expect_identical(manager$.context$snapshot, record, info = format)
    }
})

test_that("H-A: a refusal after the file was read puts the analysis back, and the tabs are not told", {
    root <- withr::local_tempdir()
    manager <- owner1224("diann", root)
    workflow <- heldBus1224(manager)
    before <- kept1224(workflow)
    record <- manager$.context$snapshot
    ev <- new.env()
    seams <- list(
        readDataWithStatusFn = function(...) list(data = data.frame(Run = c("n", "n"), value = 1:2), data_type = "peptide",
            column_mapping = list(run_col = "Run")),
        processFastaDataFn = function(...) stop("the FASTA file failed"),
        applyWorkflowWithStatusFn = function(workflowData, ...) workflowData$data_tbl <- data.frame(new = 1))
    shiny::testServer(importServer1224(workflow, ev, root, "diann", "read.tsv", "bad.fasta", seams), {
        session$setInputs(sanitize_names = FALSE, organism_name = "Homo sapiens", taxon_id = 9606,
            mixed_species_fasta = FALSE, process_data = 1L)
        session$setInputs(reimport_confirm = 1L)
        expect_match(ev$local$import_error, "Your earlier import is unchanged.", fixed = TRUE)
    })
    expect_identical(kept1224(workflow), before)
    expect_null(shiny::isolate(workflow$analysis_restart))
    expect_identical(manager$.context$snapshot, record)
})

test_that("H-A: an on-disk DIA project is as it was after an unreadable file, its record included", {
    f <- protNormCoreOwner()
    withDIAStateScope(f$manager, function() f$manager$saveState("protein_replicate_filtered", f$original, list(), "qc"))
    workflow <- heldBus1224(f$manager)
    before <- kept1224(workflow)
    record <- f$manager$.context$snapshot
    ev <- new.env()
    shiny::testServer(importServer1224(workflow, ev, withr::local_tempdir(), "diann", unreadable1224(), "none.fasta"), {
        session$setInputs(sanitize_names = TRUE, organism_name = "Homo sapiens", taxon_id = 9606,
            mixed_species_fasta = FALSE, process_data = 1L)
        session$setInputs(reimport_confirm = 1L)
        expect_match(ev$local$import_error, "Your earlier import is unchanged.", fixed = TRUE)
    })
    expect_identical(kept1224(workflow), before)
    expect_identical(f$manager$.context$snapshot, record)
})

test_that("H-A: a section of config.ini is not lost when the configuration to be written does not have it", {
    path <- withr::local_tempfile(fileext = ".ini")
    ini::write.ini(list(globalParameters = list(workflow_type = "DIA"), limpa = list(method = "none")), path)
    writeOmicConfigIni(list(globalParameters = list(workflow_type = "DIA_LIMPA")), path)
    saved <- ini::read.ini(path)
    expect_identical(saved$limpa$method, "none")
    expect_identical(saved$globalParameters$workflow_type, "DIA_LIMPA")
})

test_that("H-B: a re-saved design tells every later page and empties every Quality Control sub-tab", {
    for (omic in c("proteomics", "lipidomics")) {
        bus <- shiny::reactiveValues(state_manager = NULL, tab_status = list(setup_import = "complete",
            design_matrix = "complete", quality_control = "complete", normalization = "complete",
            differential_expression = "complete", enrichment_analysis = "complete", session_summary = "complete"),
            qc_params = list(peptide_qc = list(intensity_filter = 1), protein_qc = list(replicate_filter = 2)),
            accession_cleanup_results = list(cleanup_applied = TRUE))
        shiny::isolate(completeOmicsDesignCut(bus, omic, list(), notify = function(...) NULL))
        undone <- shiny::isolate(bus$analysis_undone)
        expect_true(all(c("normalization", "session_summary", "enrichment_analysis") %in% undone$steps), info = omic)
        expect_true(all((if (omic == "proteomics") c("peptide_qc-intensity_filter", "protein_qc-dpc_quant") else
            c("intensity", "samples", "compare")) %in% undone$qc), info = omic)
        if (omic == "proteomics") {
            expect_null(shiny::isolate(bus$accession_cleanup_results))
            expect_null(shiny::isolate(bus$qc_params)$peptide_qc$intensity_filter)
        }
    }
})

test_that("H-B: another project's folder takes the earlier Setup summary with it; the project's own keeps it", {
    for (foreign in c(TRUE, FALSE)) {
        bus <- shiny::reactiveValues(processing_log = list(setup_import = list(n_rows = 1L)), design_folder_foreign = foreign)
        signalOmicsDesignImported(NULL, bus)
        expect_identical(is.null(shiny::isolate(bus$processing_log$setup_import)), foreign)
    }
})

test_that("lows: an Undo drops the settings of the undone step only", {
    bus <- shiny::reactiveValues(
        qc_params = list(peptide_qc = list(intensity_filter = 1, qvalue_filter = 2), protein_qc = list(dpc_quant = 3)),
        accession_cleanup_results = list(cleanup_applied = TRUE))
    dropUndoneQcSettings(bus, c("peptide_qc-intensity_filter", "protein_qc-cleanup"))
    params <- shiny::isolate(bus$qc_params)
    expect_null(params$peptide_qc$intensity_filter)
    expect_identical(params$peptide_qc$qvalue_filter, 2)
    expect_identical(params$protein_qc$dpc_quant, 3)
    expect_null(shiny::isolate(bus$accession_cleanup_results))
})

test_that("lows: an Undo removes the integration input of the omic", {
    for (omic in c("proteomics", "lipidomics", "metabolomics", "transcriptomics")) {
        root <- withr::local_tempdir()
        dir.create(file.path(root, omic))
        writeLines("x", file.path(root, omic, "manifest.json"))
        dirs <- stats::setNames(list(list(integration_dir = root)), omic)
        bus <- shiny::reactiveValues(tab_status = list(), state_manager = NULL)
        shiny::testServer(function(input, output, session) {
            runOmicSummaryServer(input, output, session, dirs, omic, NULL, bus, omicGuiConfig(omic)$summary)
        }, {
            session$flushReact()
            bus$analysis_undone <- list(count = 1L, steps = "session_summary", qc = character())
            session$flushReact()
        })
        expect_false(dir.exists(file.path(root, omic)), info = omic)
    }
})

test_that("H-C: a figure of the earlier analysis is not shown until it is drawn again", {
    directory <- withr::local_tempdir()
    path <- file.path(directory, "proteins_post_norm_pca.png")
    grDevices::png(path)
    plot(1)
    grDevices::dev.off()
    normData <- shiny::reactiveValues(assay_names = "proteins", normalization_complete = TRUE, plot_refresh_trigger = 0)
    normalised <- TRUE
    shown <- function() {
        src <- NULL
        shiny::testServer(function(input, output, session) {
            output$image <- omicNormQcImageRenderer(normData, list(qc = directory), qcDirKey = "qc",
                normalisedFn = function() normalised)(1L, "pca", "post_norm")
        }, src <<- tryCatch(output$image$src, error = function(e) NULL))
        !is.null(src) && nzchar(src)
    }
    # A reopened project or a loaded session shows its own figures.
    expect_true(shown())
    shiny::isolate(normData$normalization_complete <- FALSE)
    expect_true(shown())
    # A reopened project whose steps were all undone does not.
    normalised <- FALSE
    expect_false(shown())
    # After a second import or an Undo the file left in the folder is not shown, a file written again is.
    normalised <- TRUE
    shiny::isolate({
        normData$normalization_complete <- TRUE
        normData$stale_figures <- omicNormFigureStamps(directory)
    })
    expect_false(shown())
    Sys.setFileTime(path, Sys.time() + 5)
    expect_true(shown())
})

test_that("H-C: an earlier normalisation leaves no candidate table, assay name or RUV table on the tab", {
    bus <- shiny::reactiveValues(state_manager = NULL, tab_status = list(), ruv_run_failed = FALSE)
    normData <- shiny::reactiveValues(itsd_candidate_ids = list(a = "x"), itsd_selections = list(a = 1L),
        ruv_optimization_table = "old")
    shiny::isolate({
        restartOmicNormState(normData, bus, "lipidomics")
        expect_null(normData$itsd_candidate_ids)
        expect_identical(normData$itsd_selections, list())
        resetProtNormReactiveState(normData, bus)
        expect_null(normData$ruv_optimization_table)
    })
})

test_that("H-D: the instruction after every step was undone names what works in a reopened project", {
    expect_match(DIA_SAVE_DESIGN_AGAIN, "'Import Existing Design'", fixed = TRUE)
    expect_error(abortDIANoQcTable(), "scripts/proteomics", class = "prot_norm_no_qc_table")
})

# ---- H-A in lipids, metabolites and RNA: an unreadable file after a good one ------------------------------------------------

test_that("an unreadable file leaves nothing of the earlier file to be imported in its place", {
    good <- withr::local_tempfile(fileext = ".tsv")
    utils::write.table(data.frame(Feature_ID = paste0("f", 1:5), S1 = 1:5, S2 = 6:10, check.names = FALSE), good,
        sep = "\t", row.names = FALSE, quote = FALSE)
    bad <- withr::local_tempfile(fileext = ".tsv")
    set.seed(1224)
    writeBin(as.raw(sample(1:255, 4000, replace = TRUE)), bad)
    upload <- function(path) data.frame(name = basename(path), size = file.size(path), type = "", datapath = path,
        stringsAsFactors = FALSE)
    module <- function(id, config) shiny::moduleServer(id, function(input, output, session) {
        omicImportFeatureTableServer(input, output, session, workflow_data = list(tab_status = list()),
            experiment_paths = list(), volumes = character(), config = config, complete = function(...) invisible(NULL))
    })
    withr::local_envvar(MULTISCHOLAR_TEST_MODE = "true")
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        config <- omicGuiConfig(omic)
        messages <- character()
        imported <- character()
        testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
            messages <<- c(messages, paste(as.character(ui), collapse = ""))
            invisible(NULL)
        }, .package = "shiny")
        testthat::local_mocked_bindings(
            installReimportGuard = function(...) function(proceed) proceed(function() TRUE),
            resolveOmicsImportColumn = function(...) "Feature_ID",
            resolveOmicsImportSampleColumns = function(...) c("S1", "S2"),
            processOmicImportFeatureTable = function(workflowData, request, ...) {
                imported <<- c(imported, request$assay1_file)
                invisible(NULL)
            })
        suppressWarnings(suppressMessages(shiny::testServer(module, args = list(id = "card", config = config), {
            session$flushReact() # the app has flushed before any file can be chosen; the upload watcher skips that one
            session$setInputs(assay1_file_std = upload(good), process_import = 1)
            expect_identical(length(imported), 1L, info = omic)
            session$setInputs(assay1_file_std = upload(bad), process_import = 2)
        })))
        expect_identical(length(imported), 1L, info = omic) # the page itself says why (G1-02, G2-07)
    }
})

test_that("an empty figure slot still gives width and height, so that the browser drops the old picture", {
    directory <- withr::local_tempdir()
    normData <- shiny::reactiveValues(assay_names = "proteins", normalization_complete = FALSE, plot_refresh_trigger = 0)
    answer <- NULL
    shiny::testServer(function(input, output, session) {
        output$image <- omicNormQcImageRenderer(normData, list(qc = directory), qcDirKey = "qc")(1L, "pca", "post_norm")
    }, answer <<- output$image)
    expect_identical(answer$width, "100%")
    expect_identical(answer$height, "auto")
    expect_identical(answer$alt, "Plot not generated yet: proteins_post_norm_pca.png")
})
