# Results that are not saved on disk are never shown as done; and the load message's next step is the step list's.
library(testthat)

test_that("a differential run whose results are not saved is not done on its page, card or next line", {
    why <- "The results of this differential analysis are NOT saved on disk. Saving failed."
    omics <- c(lipidomics = "LIPIDOMICS", metabolomics = "METABOLOMICS", transcriptomics = "TRANSCRIPTOMICS",
        proteomics = "DIA")
    for (omic in names(omics)) {
        da <- omicGuiConfig(omic)$da
        results <- list(significant_counts = list(assay = list(up = 1L, down = 2L)))
        bus <- shiny::reactiveValues(state_update_trigger = 0, tab_status = list(), contrasts_tbl = NULL)
        # a good run, then one whose results could not be saved
        tab <- withDaRunState(shiny::reactiveValues(da_results_list = results, analysis_complete = TRUE))
        shiny::isolate({
            expect_identical(omicDaPageState(tab, bus, NULL), "done", info = omic)
            setDaRunState(tab, "unsaved", why)
            expect_identical(omicDaPageState(tab, bus, NULL), "unsaved", info = omic)
            card <- omicDaCardText("unsaved", tab, bus, da, list())
            expect_identical(card$headline, "Results not saved", info = omic)
            expect_match(card$settings, why, fixed = TRUE, info = omic)
            expect_match(card$settings, if (omic == "proteomics") "from the earlier run" else "on this page only",
                fixed = TRUE, info = omic)
            expect_no_match(paste(card$headline, card$settings), "finished", info = omic)
            key <- if (omic == "proteomics") "differential_expression" else "differential_analysis"
            facts <- list(tab_status = NULL, ruv = FALSE, ruv_failed = FALSE, ruv_open = FALSE, filter_open = FALSE,
                normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character())
            line <- omicNextStep(omic, omics[[omic]], c(facts, list(page = key, state = "refused", variant = "unsaved",
                button = omicDaRunLabel(da))))
            expect_identical(line$text, sprintf(paste("Next: the results are not saved. Read why below, correct it, then",
                "press %s again."), omicDaRunLabel(da)), info = omic)
            expect_no_match(line$text, "Summary and report", fixed = TRUE, info = omic)
        })
    }
})

test_that("the load message names the step that is marked: none done after a failed RUV-III computation", {
    # as users have it: the RUV design panel is on
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE)
    expect_identical(protDaLoadedNextText(TRUE, TRUE, FALSE),
        "Its differential abundance results are shown. Next: open 'Summary and report'.")
    expect_identical(protDaLoadedNextText(FALSE, FALSE, FALSE), "Next: press 'Run differential abundance'.")
    expect_identical(protDaLoadedNextText(TRUE, FALSE, FALSE, outdated = TRUE, none = TRUE),
        paste0("Its differential abundance results are out of date: ", omicDaOutdatedReason(), ". Next: ",
            protDaNoComparisonText()))
    for (e in parse(testthat::test_path("test-prot-07b-da-handlers-compat.R"))) {
        if (is.call(e) && identical(e[[1L]], as.name("<-"))) eval(e, environment())
    }
    said <- character()
    testthat::local_mocked_bindings(withProgress = function(message, value, expr) force(expr),
        incProgress = function(...) invisible(NULL), updateTextAreaInput = function(...) invisible(NULL),
        updateSelectInput = function(...) invisible(NULL), updateNumericInput = function(...) invisible(NULL),
        showNotification = function(ui, ...) said <<- c(said, paste(as.character(ui), collapse = " ")), .package = "shiny")
    obj <- make_mock_protein_da_object(args = list(deAnalysisParameters = list(formula_string = "~ 0 + group")))
    components <- list(protein_quant_table = 1, design_matrix = 2, protein_id_table = 3)
    testthat::local_mocked_bindings(resolveDIAOwnedExport = function(...) NULL,
        ingestDIANativeLegacySession = function(...) FALSE, restoreDIAStateSession = function(...) invisible(NULL),
        validateProtDaFilteredSession = function(...) invisible(TRUE),
        notifyProtDesignEarlierTransform = function(...) invisible(NULL),
        resolveDIAStateValue = function(...) list(parameters = list(formula = "~ 0 + group", qvalue = 0.05, lfc = 0),
            contrasts = data.frame(friendly_names = "A-B")),
        isDIAResultManifest = function(...) TRUE, readDIAStateMetadata = function(...) list(data = list(components = components)),
        readDIAExecutionComponents = function(...) obj, diaSessionResultsBelong = function(...) TRUE,
        .package = "MultiScholaR")
    source_dir <- withr::local_tempdir()
    saveRDS(list(export_timestamp = as.POSIXct("2026-04-23 10:00:00", tz = "UTC"),
        r6_current_state_name = "correlation_filtered", r6_complete_states = list(correlation_filtered = obj),
        final_protein_count = 2L, final_sample_count = 2L,
        r6_state_history = "correlation_filtered", design_matrix = obj@design_matrix,
        contrasts_tbl = data.frame(friendly_names = "A-B"),
        config_list = list(globalParameters = list(workflow_type = "DIA_LIMPA")), current_s4_object = obj),
        file.path(source_dir, "filtered_session_data_latest.rds"))
    # the failed request stays only with the window's own export (a session of another analysis ends it)
    # the third: results that do not match what is loaded are not shown, and the run is the next step
    for (case in c("failed", "matching", "not_matching")) {
        failed <- case == "failed"
        if (case == "not_matching") testthat::local_mocked_bindings(diaSessionResultsBelong = function(...) FALSE,
            dropDIAStoredDaResults = function(...) invisible(NULL), .package = "MultiScholaR")
        manager <- structure(list(.context = new.env(parent = emptyenv())), class = "DIAStateAdapter")
        manager$.context$snapshot <- list(da_results = "results")
        workflow_data <- shiny::reactiveValues(state_manager = manager, ruv_run_failed = failed,
            tab_status = list(normalization = if (failed) "pending" else "complete",
                differential_expression = if (failed) "disabled" else "pending"))
        said <- character()
        if (failed) testthat::local_mocked_bindings(resolveDIAOwnedExport = function(...)
            readRDS(file.path(source_dir, "filtered_session_data_latest.rds")), .package = "MultiScholaR")
        if (case == "matching") testthat::local_mocked_bindings(resolveDIAOwnedExport = function(...) NULL,
            .package = "MultiScholaR")
        shiny::testServer(make_prot_da_load_session_module(shiny::reactiveValues(), workflow_data,
            list(source_dir = source_dir)), {
            session$setInputs(load_filtered_session = 1)
            session$flushReact()
        })
        message <- grep("^Session of ", said, value = TRUE)
        expect_length(message, 1L)
        last <- sub("(?s).*\n\n", "", message, perl = TRUE)
        status <- shiny::isolate(workflow_data$tab_status$differential_expression)
        if (case == "not_matching") {
            expect_identical(status, "pending")
            expect_identical(last, "Next: press 'Run differential abundance'.")
        } else if (failed) {
            expect_identical(status, "disabled")
            expect_identical(last, paste("Its differential abundance results are shown.", protNormRuvFailedTexts()$da))
        } else {
            expect_identical(status, "complete", info = paste(said, collapse = " | "))
            expect_identical(last, "Its differential abundance results are shown. Next: open 'Summary and report'.")
        }
    }
})
