# Normalising again, and a loaded table on which no filter step can be done.
library(testthat)

test_that("with only a loaded table, Skip is off too and the page asks for no filter step", {
    testthat::local_mocked_bindings(omicNormHeadNormalised = function(...) TRUE,
        omicNormPreNormalisationStep = function(...) NULL)
    for (omic in c("lipidomics", "metabolomics")) {
        data <- shiny::reactiveValues(normalization_complete = TRUE, correlation_filtering_complete = FALSE)
        bus <- shiny::reactiveValues(tab_status = list(quality_control = "complete"),
            state_manager = structure(list(), class = "DIAStateAdapter"))
        shiny::testServer(normLayoutServer(omic, data, bus, normLayoutRecord()), {
            session$flushReact()
            said <- function(id) as.character(session$getOutput(id)$html)
            expect_match(session$getOutput("skip_correlation_filter_why"), "import the data again", fixed = TRUE, info = omic)
            expect_match(said("bar_status"), "No correlation filter step can be done here", fixed = TRUE, info = omic)
            expect_no_match(paste(said("bar_status"), said("norm_card")), "neither applied|Step 1 of", info = omic)
            expect_match(said("norm_card"), "Correlation filter: not applied.", fixed = TRUE, info = omic)
            page <- shiny::isolate(bus$page_states$normalization)
            expect_identical(page$state, "done", info = omic)
            expect_true(page$loaded, info = omic)
        })
    }
})

# A session owner as the two helpers read it: the states of its history.
againManager <- function(history) {
    manager <- new.env()
    manager$getHistory <- function() as.list(history)
    class(manager) <- "DIAStateAdapter"
    manager
}

test_that("a run that did not finish does not leave the tab normalised once its result has left the history", {
    final <- list(entity_id = "old")
    testthat::local_mocked_bindings(isSavedWorkflowReference = function(x, ...) !is.null(x),
        getWorkflowStateReference = function(manager, state) list(entity_id = state))
    for (held in c(TRUE, FALSE)) {
        data <- shiny::reactiveValues(normalization_complete = TRUE, ruv_complete = TRUE, post_norm_obj = final)
        shiny::isolate(omicNormForgetLostResult(againManager(c("start", if (held) "old")), data))
        expect_identical(shiny::isolate(data$normalization_complete), held)
        expect_identical(shiny::isolate(data$ruv_complete), held)
    }
})

test_that("proteomics keeps the filter only while the history holds it", {
    testthat::local_mocked_bindings(diaStateHistory = function(manager) unlist(manager$getHistory()))
    after <- function(history) {
        data <- shiny::reactiveValues(normalization_complete = TRUE, ruv_complete = FALSE,
            correlation_filtering_complete = TRUE, correlation_filtered_obj = "table", correlation_results = list())
        forgetProtNormReplacedResult(list(state_manager = againManager(history)), data)
        shiny::isolate(c(data$normalization_complete, data$correlation_filtering_complete))
    }
    # run again: the new result, no filter yet
    expect_identical(after(c("protein_replicate_filtered", "normalized")), c(TRUE, FALSE))
    # a limpa press on the filtered table keeps it
    expect_identical(after(c("normalized", "correlation_filtered")), c(TRUE, TRUE))
    # a run that failed after going back to its start
    expect_identical(after("protein_replicate_filtered"), c(FALSE, FALSE))
})
