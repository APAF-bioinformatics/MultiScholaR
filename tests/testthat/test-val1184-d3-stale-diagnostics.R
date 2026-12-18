# VAL-1184 D3: a RUV diagnostics action (quality-control plots only) that ends "stale" because the table or project
# changed under it (the session export does this) raises no error notice; a stale step that produces analysis results
# still does. The poll's receipt is mocked (the form of test-kit252-managed-failure-text.R).

val1184Press <- function(operation, status) {
    seen <- new.env(parent = emptyenv())
    seen$notes <- character()
    seen$errors <- character()
    manager <- structure(new.env(), class = c("DIAStateAdapter", "environment"))
    manager$.context <- list(store = list(execution_owner = NULL))
    workflow_data <- shiny::reactiveValues(state_manager = manager)
    ui <- list(label = "val1184", notification = "val1184_working",
        failed = function(error) seen$errors <- c(seen$errors, conditionMessage(error)))
    testthat::local_mocked_bindings(
        workflowSessionApplication = function(session) list(),
        beginWorkflowGUIAction = function(...) {
            reservation <- new.env()
            reservation$closed <- FALSE
            reservation
        },
        finishWorkflowGUIAction = function(reservation, status, ...) reservation$closed <- TRUE,
        usesWorkflowReferenceStates = function(manager) TRUE,
        newWorkflowExecutionController = function(manager, application) list(manager = manager, job = NULL,
            application = list(config = list(policy = workflowExecutionPolicy()))),
        runWorkflowAction = function(...) "wfx-val1184",
        workflowManagedCompletionContext = function(...) NULL,
        getWorkflowStateReference = function(manager) "reference",
        pollWorkflowAction = function(owner) list(status = status, error = NULL),
        .package = "MultiScholaR")
    testthat::local_mocked_bindings(
        showNotification = function(ui, action = NULL, duration = 5, closeButton = TRUE, id = NULL,
            type = c("default", "message", "warning", "error"), session = NULL) {
            if (identical(type[[1L]], "error")) seen$notes <- c(seen$notes, paste(as.character(ui), collapse = " "))
            invisible(id %||% "notification")
        },
        removeNotification = function(id, session = NULL) invisible(id),
        .package = "shiny")
    holder <- new.env(parent = emptyenv())
    shiny::testServer(function(input, output, session) {
        holder$step <- installWorkflowManagedStep(session, input, workflow_data, operation, NULL, ui, function(result) NULL)
    }, {
        shiny::isolate(holder$step$apply(list(a = 1)))
        session$flushReact()
    })
    seen
}

test_that("VAL-1184 D3: a stale RUV diagnostics action shows no error notice", {
    seen <- val1184Press("normalization-ruv-diagnostics", "stale")
    expect_identical(seen$notes, character())
})

test_that("VAL-1184 D3: a stale step that produces analysis results still shows the error notice", {
    seen <- val1184Press("protein_replicate_filter", "stale")
    expect_length(seen$notes, 1L)
    expect_match(seen$notes, "the table or the project changed", fixed = TRUE)
})

test_that("VAL-1184 D3: a RUV diagnostics action that fails otherwise still shows its error notice", {
    seen <- val1184Press("normalization-ruv-diagnostics", "memory_guard")
    expect_length(seen$notes, 1L)
})
