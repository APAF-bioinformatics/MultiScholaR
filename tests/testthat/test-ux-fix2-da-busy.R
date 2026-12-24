# The differential analysis while a step runs, and before the correlation filter was applied or skipped. Synthetic.

daBusySession <- function() shiny::MockShinySession$new()

# A managed step as `installWorkflowManagedStep` leaves it on the session, its action held in a reactiveVal.
daBusyStep <- function(session, label) {
    action <- shiny::reactiveVal(NULL)
    step <- new.env()
    step$label <- label
    step$active <- function() action()
    data <- session$userData
    data$workflow_steps <- c(data$workflow_steps, list(step))
    if (is.null(data$workflow_steps_changed)) data$workflow_steps_changed <- shiny::reactiveVal(0L)
    action
}

daFigures <- "The Normalization tab is still making its figures. This can take a minute or more. You can run the differential analysis when they have finished."
daFilter <- "Not ready yet: finish the Normalization tab first (run it, then apply or skip the correlation filter)."

test_that("the reason says which step holds the application", {
    session <- daBusySession()
    norm <- daBusyStep(session, "proteomics step")
    text <- function() shiny::isolate(workflowDaBusyText(workflowSessionRunningStep(session)))
    expect_null(text())
    norm(list(operation = "normalization-qc-figures"))
    expect_identical(text(), daFigures)
    norm(list(operation = "protein-pearson-pairs"))
    expect_identical(text(), "Another step is still running. You can run the differential analysis when it has finished.")
    norm(list(operation = "DA-contrast-output"))
    expect_identical(text(), "The differential analysis is already running. Its result will appear on this page.")
    norm(NULL)
    expect_null(text())
})

test_that("every managed step registers itself, and a second press of a running step stays on screen in plain words", {
    session <- daBusySession()
    notes <- list()
    local_mocked_bindings(showNotification = function(ui, ..., duration = 5, type = "default") {
        notes[[length(notes) + 1L]] <<- list(text = ui, duration = duration)
    }, .package = "shiny")
    local_mocked_bindings(workflowSessionApplication = function(session) "application",
        beginWorkflowGUIAction = function(...) cli::cli_abort("another heavy action is active", class = "workflow_execution_busy"),
        .package = "MultiScholaR")
    seen <- NULL
    step <- shiny::withReactiveDomain(session, installWorkflowManagedStep(session, NULL, list(state_manager = NULL), "op",
        publication = list(), ui = list(label = "lipidomics step", notification = "n", failed = function(error) seen <<- error),
        deliver = identity))
    expect_length(session$userData$workflow_steps, 1L)
    shiny::isolate(shiny::withReactiveDomain(session, step$apply(list())))
    expect_identical(notes[[1L]]$text, "Another step is still running, so nothing was done. Press the button again when it has finished.")
    expect_null(notes[[1L]]$duration)
    expect_identical(conditionMessage(seen), notes[[1L]]$text)
})

test_that("a proteomics table before the correlation filter is not ready, on every route", {
    pending <- function(type, state) {
        manager <- new.env()
        manager$workflow_type <- type
        manager$current_state <- state
        protDaCorrelationPending(manager)
    }
    for (type in c("DIA", "LFQ", "TMT", "DIA_LIMPA")) {
        expect_true(pending(type, "normalized"), label = type)
        expect_false(pending(type, "correlation_filtered"), label = type)
    }
    for (type in c("DIA", "LFQ", "TMT")) expect_true(pending(type, "ruv_corrected"), label = type)
    expect_false(pending("DIA_LIMPA", "ruv_corrected"))
    expect_false(pending("DIA_LIMPA", "ruv_covariates"))
    manager <- new.env()
    manager$workflow_type <- "TMT"
    manager$current_state <- "normalized"
    expect_identical(omicDaPluginRunBlocker(list(state_manager = manager)), daFilter)
})

test_that("the proteomics blocker and status say that a step is running, and recover when it ends", {
    session <- daBusySession()
    action <- daBusyStep(session, "proteomics step")
    manager <- new.env()
    manager$workflow_type <- "DIA_LIMPA"
    manager$current_state <- "correlation_filtered"
    blocker <- function() shiny::isolate(shiny::withReactiveDomain(session, omicDaPluginRunBlocker(list(state_manager = manager))))
    action(list(operation = "normalization-qc-figures"))
    expect_identical(blocker(), daFigures)
    action(NULL)
    expect_null(blocker())
})

test_that("lipid, metabolite and RNA Run does not wait for its own omic's quiet picture, and waits for another's", {
    running <- list(label = "lipidomics step", operation = "lipid_final_pca")
    testthat::local_mocked_bindings(workflowSessionRunningStep = function(session) running)
    expect_null(omicDaHoldingStep(NULL, "lipidomics"))
    expect_identical(omicDaHoldingStep(NULL, "metabolomics"), running)
    running <- list(label = "lipidomics step", operation = "lipid_norm")
    expect_identical(omicDaHoldingStep(NULL, "lipidomics"), running)
})
