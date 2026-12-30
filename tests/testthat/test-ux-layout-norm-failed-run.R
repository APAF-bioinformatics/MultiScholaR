# After a run that did not finish and left no result: the tab is not normalised, and the page says the run did not finish.
library(testthat)

test_that("RNA: a failed second run does not leave the tab normalised", {
    testthat::local_mocked_bindings(isSavedWorkflowReference = function(x, ...) !is.null(x),
        getWorkflowStateReference = function(manager, state = NULL) list(entity_id = state %||% "start"),
        # the run rule went back to the table the run starts from: the first result has left the history
        omicNormApplyRunStart = function(binding, manager, ...) {
            manager$h <- "start"
            TRUE
        })
    manager <- new.env()
    manager$h <- c("start", "result")
    manager$getHistory <- function() as.list(manager$h)
    class(manager) <- "DIAStateAdapter"
    data <- shiny::reactiveValues(normalization_complete = TRUE, ruv_complete = TRUE, ruv_corrected_obj = list(entity_id = "result"))
    failing <- list(in_process = function(binding, manager, settings, normData, config, addLog, paths, finish, failed)
        failed(simpleError("engine stopped")))
    shiny::isolate(runTrxNormalisation(failing, omicGuiConfig("transcriptomics")$binding$binding, manager,
        list(ruv_design = "none"), data, list(), list(), addLog = function(...) NULL, notify = function(...) NULL,
        setStatus = function(...) NULL))
    expect_false(shiny::isolate(data$normalization_complete))
    expect_false(shiny::isolate(data$ruv_complete))
    expect_true(shiny::isolate(data$run_unfinished))
})

test_that("the page says the last run did not finish, until a run does", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics", "proteomics")) {
        data <- shiny::reactiveValues(normalization_complete = FALSE, correlation_filtering_complete = FALSE,
            run_unfinished = TRUE)
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"))
        shiny::testServer(normLayoutServer(omic, data, bus, normLayoutRecord()), {
            session$flushReact()
            said <- function() paste(as.character(session$getOutput("bar_status")$html),
                as.character(session$getOutput("norm_card")$html))
            card <- as.character(session$getOutput("norm_card")$html)
            expect_match(said(), "The last run did not finish. Run it again.", fixed = TRUE, info = omic)
            expect_match(card, "No result yet", fixed = TRUE, info = omic)
            expect_no_match(said(), "Not run yet", fixed = TRUE, info = omic)
            # the advice stands once on the card
            expect_no_match(card, "Press Run", fixed = TRUE, info = omic)
            expect_length(gregexpr("Run it again", card, fixed = TRUE)[[1L]], 1L)
            data$normalization_complete <- TRUE
            session$flushReact()
            data$normalization_complete <- FALSE
            session$flushReact()
            expect_no_match(said(), "did not finish", fixed = TRUE, info = omic)
        })
    }
})

test_that("RNA: a first run that fails is told", {
    testthat::local_mocked_bindings(omicNormApplyRunStart = function(binding, manager, ...) TRUE)
    data <- shiny::reactiveValues(normalization_complete = FALSE, ruv_complete = FALSE)
    failing <- list(in_process = function(binding, manager, settings, normData, config, addLog, paths, finish, failed)
        failed(simpleError("engine stopped")))
    shiny::isolate(runTrxNormalisation(failing, omicGuiConfig("transcriptomics")$binding$binding,
        structure(list(), class = "DIAStateAdapter"), list(ruv_design = "none"), data, list(), list(),
        addLog = function(...) NULL, notify = function(...) NULL, setStatus = function(...) NULL))
    expect_true(shiny::isolate(data$run_unfinished))
    expect_false(shiny::isolate(data$normalization_complete))
})

test_that("lipids and metabolites: a first run that fails is told, without a result to lose", {
    data <- shiny::reactiveValues(normalization_complete = FALSE, ruv_complete = FALSE)
    expect_false(shiny::isolate(omicNormForgetLostResult(structure(list(), class = "DIAStateAdapter"), data)))
    expect_true(shiny::isolate(data$run_unfinished))
})

test_that("proteomics: a first run that fails is told", {
    testthat::local_mocked_bindings(diaStateHistory = function(manager) "protein_replicate_filtered",
        resolveProtNormReferenceSettings = function(input) stop("engine stopped"))
    data <- shiny::reactiveValues(normalization_complete = FALSE, ruv_complete = FALSE)
    said <- NULL
    runProtNormNormalizationWorkflow(list(), list(state_manager = structure(list(), class = "DIAStateAdapter")), data,
        list(), "proteomics", "test", NULL, NULL, NULL, handleErrorFn = function(error) said <<- error)
    expect_false(is.null(said))
    expect_true(shiny::isolate(data$run_unfinished))
})

test_that("proteomics: what a finished run keeps does not say a run did not finish", {
    testthat::local_mocked_bindings(diaStateHistory = function(manager) "protein_replicate_filtered")
    data <- shiny::reactiveValues(normalization_complete = FALSE, ruv_complete = FALSE)
    manager <- structure(list(), class = "DIAStateAdapter")
    shiny::isolate(forgetProtNormReplacedResult(list(state_manager = manager), data))
    expect_null(shiny::isolate(data$run_unfinished))
})
