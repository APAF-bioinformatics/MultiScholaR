# VAL-1184 D3: a RUV diagnostics action (quality-control plots only) that ends "stale" because the table or project
# changed under it (the session export does this) raises no error notice; a stale step that produces abundance results
# still does. The poll's receipt is mocked (the form of test-kit252-managed-failure-text.R).

val1184Press <- function(operation, status) {
    seen <- new.env(parent = emptyenv())
    seen$notes <- character()
    seen$errors <- character()
    seen$released <- FALSE
    seen$error_logs <- character()
    seen$error_classes <- character()
    manager <- structure(new.env(), class = c("DIAStateAdapter", "environment"))
    manager$.context <- list(store = list(execution_owner = NULL))
    workflow_data <- shiny::reactiveValues(state_manager = manager)
    ui <- list(label = "val1184", notification = "val1184_working",
        failed = function(error) {
            seen$errors <- c(seen$errors, conditionMessage(error))
            seen$error_classes <- c(seen$error_classes, class(error))
        })
    testthat::local_mocked_bindings(
        workflowSessionApplication = function(session) list(),
        beginWorkflowGUIAction = function(...) {
            reservation <- new.env()
            reservation$closed <- FALSE
            reservation
        },
        finishWorkflowGUIAction = function(reservation, status, ...) {
            seen$released <- TRUE
            reservation$closed <- TRUE
        },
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
    testthat::local_mocked_bindings(
        log_error = function(...) {
            seen$error_logs <- c(seen$error_logs, paste0(...))
            invisible(NULL)
        },
        .package = "logger")
    holder <- new.env(parent = emptyenv())
    shiny::testServer(function(input, output, session) {
        holder$step <- installWorkflowManagedStep(session, input, workflow_data, operation, NULL, ui, function(result) NULL)
    }, {
        shiny::isolate(holder$step$apply(list(a = 1)))
        session$flushReact()
        seen$active <- shiny::isolate(holder$step$active())
    })
    seen
}

test_that("VAL-1184 D3: a stale RUV diagnostics action (every route) shows no error notice, tells the runner and is released", {
    for (operation in c("normalization-ruv-diagnostics", "lipid_ruv_diagnostics", "metab_ruv_diagnostics", "trx_ruv_diagnostics")) {
        seen <- val1184Press(operation, "stale")
        expect_identical(seen$notes, character(), info = operation)
        expect_length(seen$errors, 1L)
        expect_true("workflow_managed_stale_diagnostics" %in% seen$error_classes, info = operation)
        expect_true(seen$released, info = operation)
        expect_null(seen$active)
        expect_identical(seen$error_logs, character(), info = operation)
    }
})

test_that("VAL-1184 D3: a stale step that produces abundance results still shows the error notice", {
    seen <- val1184Press("protein_replicate_filter", "stale")
    expect_length(seen$notes, 1L)
    expect_match(seen$notes, "the table or the project changed", fixed = TRUE)
    expect_false("workflow_managed_stale_diagnostics" %in% seen$error_classes)
})

test_that("VAL-1184 D3: a RUV diagnostics action that fails otherwise still shows its error notice", {
    seen <- val1184Press("normalization-ruv-diagnostics", "memory_guard")
    expect_length(seen$notes, 1L)
})

test_that("VAL-1184 D3: the omic runner asks for stale diagnostics once more, and a second stale result is the failure", {
    applied <- character()
    told <- 0L
    callbacks <- NULL
    testthat::local_mocked_bindings(workflowSessionApplication = function(session) "application",
        installWorkflowManagedStep = function(session, a, workflow_data, b, publication, ui, deliver, read_result) {
            callbacks <<- list(ui = ui, deliver = deliver)
            list(apply = function(parameters, operation, context) applied <<- c(applied, operation),
                active = function() NULL, pending = function() NULL)
        }, .package = "MultiScholaR")
    session <- shiny::MockShinySession$new()
    runner <- installWorkflowOmicsActions(session, list(), "lipidomics", "label", list())
    stale <- structure(class = c("workflow_managed_stale_diagnostics", "simpleError", "error", "condition"),
        list(message = "stale", call = NULL))
    runner$run(list(omicsManagedProduct("lipid_ruv_diagnostics", list(), function(result) NULL)),
        failed = function(error) told <<- told + 1L)
    expect_identical(applied, "lipid_ruv_diagnostics")
    callbacks$ui$failed(stale)
    expect_identical(applied, c("lipid_ruv_diagnostics", "lipid_ruv_diagnostics"))
    expect_identical(told, 0L)
    callbacks$ui$failed(stale)
    expect_identical(applied, c("lipid_ruv_diagnostics", "lipid_ruv_diagnostics"))
    expect_identical(told, 1L)
    # A new run starts with a fresh retry (`begin()` resets it): its first stale result is asked for again.
    runner$run(list(omicsManagedProduct("lipid_ruv_diagnostics", list(), function(result) NULL)),
        failed = function(error) told <<- told + 1L)
    expect_length(applied, 3L)
    callbacks$ui$failed(stale)
    expect_length(applied, 4L)
    expect_identical(told, 1L)
})

test_that("VAL-1184 D3: the omic runner does not retry any other failure", {
    applied <- character()
    told <- 0L
    callbacks <- NULL
    testthat::local_mocked_bindings(workflowSessionApplication = function(session) "application",
        installWorkflowManagedStep = function(session, a, workflow_data, b, publication, ui, deliver, read_result) {
            callbacks <<- list(ui = ui, deliver = deliver)
            list(apply = function(parameters, operation, context) applied <<- c(applied, operation),
                active = function() NULL, pending = function() NULL)
        }, .package = "MultiScholaR")
    session <- shiny::MockShinySession$new()
    runner <- installWorkflowOmicsActions(session, list(), "lipidomics", "label", list())
    runner$run(list(omicsManagedProduct("lipid_ruv_diagnostics", list(), function(result) NULL)),
        failed = function(error) told <<- told + 1L)
    expect_length(applied, 1L)
    callbacks$ui$failed(simpleError("x"))
    expect_length(applied, 1L)
    expect_identical(told, 1L)
})

# The correlation tab's final PCA is a picture only: nothing is committed. Pressing "Skip" while the worker draws it
# moves the head, so its result is out of date and is dropped; that must not be reported as a failed normalisation step.
test_that("a stale final PCA picture shows no error notice and is asked for once more", {
    for (operation in c("lipid_final_pca", "metab_final_pca")) {
        seen <- val1184Press(operation, "stale")
        expect_identical(seen$notes, character(), info = operation)
        expect_true("workflow_managed_stale_diagnostics" %in% seen$error_classes, info = operation)
        expect_true(seen$released, info = operation)
        expect_identical(seen$error_logs, character(), info = operation)
    }
})

test_that("a stale step that commits a table is still refused with its notice", {
    for (operation in c("lipid_log2", "metab_ruv", "metab_between_sample_normalisation")) {
        seen <- val1184Press(operation, "stale")
        expect_length(seen$notes, 1L)
        expect_match(seen$notes, "the table or the project changed", fixed = TRUE)
        expect_false("workflow_managed_stale_diagnostics" %in% seen$error_classes, info = operation)
    }
})
