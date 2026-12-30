# After a run that did not finish, the card and the bar give the reason the app has, as plain text, for the last run only.
library(testthat)

reasonShown <- function(omic, data) {
    bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"))
    said <- NULL
    shiny::testServer(normLayoutServer(omic, data, bus, normLayoutRecord()), {
        session$flushReact()
        said <<- c(bar = as.character(session$getOutput("bar_status")$html),
            card = as.character(session$getOutput("norm_card")$html))
    })
    said
}

reasonExpect <- function(data, omic, reason) {
    for (part in reasonShown(omic, data)) {
        expect_match(part, paste("The last run did not finish. Reason:", reason), fixed = TRUE)
        expect_no_match(part, "Run it again", fixed = TRUE)
    }
}

test_that("proteins: a refusal and a failure each give their reason", {
    for (case in list(function() rlang::abort("Choose a <b>method</b> first.", class = "a_refusal"),
        function() stop("engine stopped"))) {
        testthat::local_mocked_bindings(diaStateHistory = function(manager) "protein_replicate_filtered",
            resolveProtNormReferenceSettings = function(input) case())
        data <- shiny::reactiveValues(normalization_complete = FALSE, ruv_complete = FALSE, run_reason = "an older one")
        runProtNormNormalizationWorkflow(list(), list(state_manager = structure(list(), class = "DIAStateAdapter")), data,
            list(), "proteomics", "test", NULL, NULL, NULL, handleErrorFn = function(error) NULL)
        reason <- shiny::isolate(data$run_reason)
        expect_match(reason, "method|engine stopped")
        # shown as text, never as HTML
        reasonExpect(data, "proteomics", htmltools::htmlEscape(reason))
    }
})

test_that("lipids and metabolites: a failure in the app gives its reason", {
    testthat::local_mocked_bindings(readWorkflowOmicsState = function(...) stop("engine stopped"))
    data <- shiny::reactiveValues(normalization_complete = FALSE, ruv_complete = FALSE)
    expect_false(shiny::isolate(runWorkflowOmicsInProcessNormalisation(NULL, NULL, list(), data, list(),
        addLog = function(...) NULL, advance = function(...) NULL, notify = function(...) NULL, finish = function() NULL,
        itsd_table = NULL)))
    shiny::isolate(omicNormForgetLostResult(NULL, data))
    for (omic in c("lipidomics", "metabolomics")) reasonExpect(data, omic, "engine stopped")
})

test_that("RNA: a failed run gives its reason, and a good run takes it away", {
    testthat::local_mocked_bindings(omicNormApplyRunStart = function(binding, manager, ...) TRUE,
        getWorkflowStateReference = function(manager, state = NULL) list(entity_id = "start"))
    data <- shiny::reactiveValues(normalization_complete = FALSE, ruv_complete = FALSE)
    press <- function(sequence) shiny::isolate(runTrxNormalisation(list(in_process = sequence),
        omicGuiConfig("transcriptomics")$binding$binding, structure(list(), class = "DIAStateAdapter"),
        list(ruv_design = "none"), data, list(), list(), addLog = function(...) NULL, notify = function(...) NULL,
        setStatus = function(...) NULL))
    press(function(binding, manager, settings, normData, config, addLog, paths, finish, failed)
        failed(simpleError("too few genes")))
    reasonExpect(data, "transcriptomics", "too few genes")
    press(function(binding, manager, settings, normData, config, addLog, paths, finish, failed) finish())
    expect_null(shiny::isolate(data$run_reason))
    for (part in reasonShown("transcriptomics", data)) expect_no_match(part, "did not finish", fixed = TRUE)
})

test_that("a new import or a loaded session takes the reason away", {
    data <- shiny::reactiveValues(normalization_complete = FALSE, run_unfinished = TRUE, run_reason = "engine stopped")
    bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"))
    shiny::testServer(normLayoutServer("lipidomics", data, bus, normLayoutRecord()), {
        session$flushReact()
        bus$design_session_loaded <- list(at = Sys.time())
        session$flushReact()
        expect_null(data$run_reason)
        expect_false(data$run_unfinished)
    })
})

test_that("a failed run with no RUV mode in its settings is stopped as one that asked for RUV, without an error", {
    data <- new.env()
    expect_true(omicsRuvRunStopped(data, list(), function(...) NULL, simpleError("engine stopped"), FALSE,
        function(text) NULL))
    expect_false(data$normalization_complete)
})

# Lipids and metabolites with an RUV option chosen: the RUV sentence only for a failure of the RUV step itself.
reasonStopped <- function(error) {
    data <- shiny::reactiveValues(normalization_complete = FALSE, ruv_complete = FALSE,
        run_reason = conditionMessage(error))
    shiny::isolate(omicsRuvRunStopped(data, list(ruv_mode = "auto"), function(...) NULL, error, FALSE,
        function(text) NULL))
    data
}

reasonFailed <- function(omic, data) {
    bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"), ruv_run_failed = TRUE,
        ruv_correction_selected = TRUE)
    said <- NULL
    shiny::testServer(normLayoutServer(omic, data, bus, normLayoutRecord()), {
        session$flushReact()
        said <<- c(bar = as.character(session$getOutput("bar_status")$html),
            card = as.character(session$getOutput("norm_card")$html))
    })
    said
}

test_that("RUV chosen and another failure: lipids and metabolites give that reason, not the RUV sentence", {
    data <- reasonStopped(simpleError("the worker ran out of memory"))
    for (omic in c("lipidomics", "metabolomics")) for (part in reasonFailed(omic, data)) {
        expect_match(part, "The last run did not finish. Reason: the worker ran out of memory", fixed = TRUE)
        expect_no_match(part, "unwanted variation", fixed = TRUE)
    }
    facts <- list(tab_status = list(quality_control = "complete", normalization = "pending"), page = "normalization",
        state = "refused", button = "Run normalisation", ruv = TRUE, ruv_open = TRUE, ruv_failed = TRUE,
        filter_open = FALSE, normalised = FALSE, no_samples = FALSE, comparisons = 1L, outdated = character())
    expect_no_match(omicNextStep("lipidomics", NULL, facts)$text, "RUV", fixed = TRUE)
})

test_that("a failure of the RUV step keeps the RUV sentence, with the reason", {
    data <- reasonStopped(rlang::catch_cnd(rlang::abort("no corrected values", class = "omics_ruv_failed")))
    for (omic in c("lipidomics", "metabolomics")) {
        said <- reasonFailed(omic, data)
        expect_match(said[["bar"]], "The correction for unwanted variation was not applied. Reason: no corrected values",
            fixed = TRUE)
        expect_match(said[["card"]], "could not be applied", fixed = TRUE)
        expect_match(said[["card"]], "Reason: no corrected values", fixed = TRUE)
        expect_no_match(said[["card"]], "in the log", fixed = TRUE)
    }
})

test_that("every load signal and a new import end a stopped RUV run", {
    signals <- c("design_session_loaded", "native_session_restored", "session_norm_tab", "omics_session_loaded")
    for (omic in c("lipidomics", "metabolomics")) for (signal in signals) {
        data <- shiny::reactiveValues(normalization_complete = FALSE, run_unfinished = TRUE, run_reason = "stopped")
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"), ruv_run_failed = TRUE)
        shiny::testServer(normLayoutServer(omic, data, bus, normLayoutRecord()), {
            session$flushReact()
            bus[[signal]] <- list(at = Sys.time())
            session$flushReact()
            expect_false(bus$ruv_run_failed, info = paste(omic, signal))
            expect_null(data$run_reason)
        })
    }
    bus <- shiny::reactiveValues(tab_status = list(setup_import = "complete"), ruv_run_failed = TRUE)
    shiny::isolate(tickOmicsSessionSteps(bus))
    expect_false(shiny::isolate(bus$ruv_run_failed))
    expect_true(is.numeric(shiny::isolate(bus$omics_session_loaded)) ||
        inherits(shiny::isolate(bus$omics_session_loaded), "POSIXct"))
    bus$ruv_run_failed <- TRUE
    shiny::isolate(restartOmicAnalysis(bus, omicGuiConfig("lipidomics"), announce = FALSE))
    expect_false(shiny::isolate(bus$ruv_run_failed))
})

test_that("a refused press gives its own reason", {
    testthat::local_mocked_bindings(omicNormRunStart = function(...) stop("the table has changed"))
    data <- shiny::reactiveValues()
    shiny::isolate(omicNormApplyRunStart(NULL, NULL, data, function(...) NULL))
    expect_identical(shiny::isolate(data$run_reason), "the table has changed")

    # outside an app there is no session to show the notice in
    testthat::local_mocked_bindings(showNotification = function(...) NULL, .package = "shiny")
    testthat::local_mocked_bindings(omicNormRuvDesignChoice = function(...) {
        rlang::abort("Choose a number of factors.", class = "omic_norm_ruv_design_invalid")
    }, omicNormRuvRunTable = function(...) NULL, omicNormRuvInput = function(input, ...) input)
    for (run in list(
        function(data) runOmicNormPipeline(list(), list(state_manager = TRUE), list(), data, function(...) NULL,
            NULL, omicGuiConfig("lipidomics")),
        function(data) runOmicNormHandler(list(), list(state_manager = TRUE), list(), data, function(...) NULL,
            omicGuiConfig("transcriptomics")))) {
        data <- shiny::reactiveValues(run_reason = "an older one")
        shiny::isolate(run(data))
        expect_identical(shiny::isolate(data$run_reason), "Choose a number of factors.")
    }
})
