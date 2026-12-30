# Re-audit of the undo repairs: a limited cut keeps the pages of the steps still in force; a refused or cancelled later
# import shows the kept design and differential analysis again; its file restore never deletes a file that was there.

test_that("N1: a cut back to Accession Cleanup lets go of the removed steps only", {
    bus <- shiny::reactiveValues(state_manager = NULL, tab_status = list(setup_import = "complete",
        design_matrix = "complete", quality_control = "complete", normalization = "complete",
        differential_expression = "complete", enrichment_analysis = "complete", session_summary = "complete"),
        qc_params = list(peptide_qc = list(intensity_filter = 1), protein_qc = list(rollup = 2, replicate_filter = 3)),
        accession_cleanup_results = list(cleanup_applied = TRUE))
    shiny::isolate(completeOmicsDesignCut(bus, "proteomics", list(), notify = function(...) NULL,
        removedStates = c("protein_accession_cleaned", "protein_replicate_filtered", "normalized")))
    undone <- shiny::isolate(bus$analysis_undone)
    expect_setequal(undone$qc, c("protein_qc-cleanup", "protein_qc-replicate_filter"))
    expect_identical(shiny::isolate(bus$qc_params)$peptide_qc$intensity_filter, 1)
    expect_identical(shiny::isolate(bus$qc_params)$protein_qc$rollup, 2)
    expect_null(shiny::isolate(bus$qc_params)$protein_qc$replicate_filter)
    expect_true(all(c("normalization", "session_summary") %in% undone$steps))
})

test_that("N2: a restored import tells the design builder to take the kept design and shows the differential abundance results again", {
    bus <- shiny::reactiveValues(state_manager = NULL)
    localData <- shiny::reactiveValues()
    shiny::isolate(restoreProtImportState(bus, localData,
        list(fields = list(), local = list(), files = character(), copies = character(), existed = logical())))
    expect_equal(shiny::isolate(bus$import_restored), 1)

    design <- data.frame(Run = c("a", "b"), group = c("WT", "KO"), replicates = c(1, 1))
    bus <- shiny::reactiveValues(design_matrix = design, contrasts_tbl = data.frame(contrasts = "groupKO-groupWT"),
        design_folder_foreign = FALSE)
    signal <- NULL
    plugins <- list(import = function(...) NULL, commit = function(...) NULL, previews = function(...) NULL,
        builder = function(workflow_data, config, design_imported) {
            signal <<- design_imported
            shiny::reactiveVal(NULL)
        })
    shiny::testServer(function(input, output, session) {
        registerOmicsDesignServer(input, output, session, bus, list(source_dir = tempfile()), NULL, NULL,
            omicGuiConfig("proteomics"), plugins = plugins)
    }, {
        session$flushReact()
        expect_null(shiny::isolate(signal()))
        bus$import_restored <- 1
        session$flushReact()
        expect_identical(shiny::isolate(signal())$design_matrix, design)
    })

    results <- list(contrasts = data.frame(friendly_names = "KO_vs_WT"))
    bus <- shiny::reactiveValues(state_manager = NULL, da_analysis_results_list = results)
    da <- shiny::reactiveValues(da_results_list = NULL, analysis_complete = FALSE)
    shiny::testServer(function(input, output, session) {
        da_server_init_handlers(input, output, session, da, bus, NULL)
    }, {
        session$flushReact()
        bus$import_restored <- 1
        session$flushReact()
        expect_identical(shiny::isolate(da$da_results_list), results)
        expect_true(shiny::isolate(da$analysis_complete))
    })
})

test_that("N3: a refused import never deletes a project file whose safety copy could not be made", {
    skip_on_os("windows")
    source_dir <- withr::local_tempdir()
    config <- file.path(source_dir, "config.ini")
    writeLines("[globalParameters]", config)
    Sys.chmod(config, "000")
    skip_if(file.access(config, 4) == 0, "the file stays readable to this user")
    bus <- shiny::reactiveValues(state_manager = NULL)
    localData <- shiny::reactiveValues()
    snapshot <- suppressWarnings(shiny::isolate(snapshotProtImportState(bus, localData, list(source_dir = source_dir))))
    Sys.chmod(config, "600")
    # A file the import itself made is still taken away.
    made <- file.path(source_dir, "fasta_metadata.RDS")
    saveRDS(1, made)
    shiny::isolate(restoreProtImportState(bus, localData, snapshot))
    expect_true(file.exists(config))
    expect_false(file.exists(made))
})

test_that("nit: a refused route change leaves no temporary copy of the project files behind", {
    source_dir <- withr::local_tempdir()
    writeLines("[globalParameters]", file.path(source_dir, "config.ini"))
    bus <- shiny::reactiveValues(state_manager = NULL, data_tbl = data.frame(a = 1))
    localData <- shiny::reactiveValues(experiment_paths = list(source_dir = source_dir))
    before <- list.files(tempdir(), pattern = "^kept-import-")
    runProtImportProcessingSafely(function() rlang::abort("another route", class = "workflow_route_fixed"), bus,
        localData, logError = function(...) NULL, removeModal = function() NULL)
    expect_identical(list.files(tempdir(), pattern = "^kept-import-"), before)
})

test_that("nit: a single setting the session does not hold is kept in config.ini", {
    path <- withr::local_tempfile(fileext = ".ini")
    ini::write.ini(list(globalParameters = list(workflow_type = "DIA", fasta_file = "kept.fasta")), path)
    writeOmicConfigIni(list(globalParameters = list(workflow_type = "DIA_LIMPA")), path)
    saved <- ini::read.ini(path)
    expect_identical(saved$globalParameters$fasta_file, "kept.fasta")
    expect_identical(saved$globalParameters$workflow_type, "DIA_LIMPA")
})

test_that("nit: a folder whose column mapping names no ID column is refused in plain words", {
    root <- withr::local_tempdir()
    design <- data.frame(Run = c("A_1", "B_1"), group = c("A", "B"), replicates = c(1, 1))
    values <- data.frame(id = c("m1", "m2"), A_1 = 1:2, B_1 = 3:4)
    suppressMessages(writeOmicsDesignArtifacts(root, list(design_matrix = design, data_cln = list(assay = values)),
        list(metabolite_id_col = NULL, sample_columns = design$Run), NULL))
    writeLines("[globalParameters]", file.path(root, "config.ini"))
    expect_error(suppressMessages(readOmicsDesignImport(root, validateOmicGuiConfig(omicGuiConfig("metabolomics")), root)),
        "does not name the ID column", class = "omics_design_import_failed")
})
