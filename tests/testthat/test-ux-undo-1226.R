# Re-check of the undo lane (2026-12-26): three small points.

test_that("a restored import does not show a differential analysis that an Undo had taken away", {
    results <- list(contrasts = data.frame(friendly_names = "KO_vs_WT"))
    bus <- shiny::reactiveValues(state_manager = NULL, da_analysis_results_list = results,
        tab_status = list(differential_expression = "disabled"))
    da <- shiny::reactiveValues(da_results_list = NULL, analysis_complete = FALSE)
    shiny::testServer(function(input, output, session) {
        da_server_init_handlers(input, output, session, da, bus, NULL)
    }, {
        session$flushReact()
        bus$import_restored <- 1
        session$flushReact()
        expect_null(shiny::isolate(da$da_results_list))
        expect_false(shiny::isolate(da$analysis_complete))
    })
})

test_that("undoing the peptide accession cleanup of DIA with limpa drops its recorded setting", {
    bus <- shiny::reactiveValues(accession_cleanup_results = NULL,
        qc_params = list(peptide_qc = list(peptide_accession_cleanup = list(a = 1), log2_matrix = list(a = 1))))
    shiny::isolate(dropUndoneQcSettings(bus, "peptide_qc-accession_cleanup"))
    expect_identical(names(shiny::isolate(bus$qc_params$peptide_qc)), "log2_matrix")
})

test_that("a project file that could not be restored is named, not called unchanged", {
    skip_on_os("windows")
    source_dir <- withr::local_tempdir()
    config <- file.path(source_dir, "config.ini")
    writeLines("[globalParameters]", config)
    Sys.chmod(config, "000")
    skip_if(file.access(config, 4) == 0, "the file stays readable to this user")
    bus <- shiny::reactiveValues(state_manager = NULL)
    panel <- shiny::reactiveValues()
    snapshot <- suppressWarnings(shiny::isolate(snapshotProtImportState(bus, panel, list(source_dir = source_dir))))
    Sys.chmod(config, "600")
    shiny::isolate(resetProtImportWorkflowStateOnError(bus, panel, "boom", logError = function(...) NULL,
        removeModal = function() NULL, showNotification = function(...) NULL, messageFn = function(...) NULL,
        earlierImport = snapshot))
    text <- shiny::isolate(panel$import_error)
    expect_match(text, "config.ini could not be put back. Import the earlier data again.", fixed = TRUE)
    expect_false(grepl("is unchanged", text, fixed = TRUE))

    panel$earlier_import <- snapshot
    shown <- character()
    shiny::isolate(cancelProtImportOrganismSelection(bus, panel, removeModal = function() NULL,
        showNotification = function(ui, ...) shown <<- c(shown, ui), logInfo = function(...) NULL))
    expect_match(shown, "config.ini could not be put back", fixed = TRUE)
    expect_match(shiny::isolate(panel$import_error), "no organism was chosen", fixed = TRUE)
})
