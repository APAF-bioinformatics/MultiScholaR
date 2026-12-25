# UX review 2026-12-22, package qc-revert: A1 (Revert label and confirmation), A2 (a step finished on another tab is not an
# error), A12 (the "already done" refusal is a plain notice naming the current step), A40 (plain figure alt text).

uxFakeManager <- function(history) {
    manager <- structure(new.env(), class = c("DIAStateAdapter", "environment"))
    manager$.context <- list(snapshot = list(state_history = as.list(history)), store = list(execution_owner = NULL))
    manager
}

uxHistory <- c("raw_data_s4", "qvalue_filtered", "precursor_rollup", "intensity_filtered", "sample_filtered")

test_that("A1: the Undo button names what its own tab undoes", {
    expect_identical(qcUndoLabel(uxFakeManager(uxHistory)), "Undo last step (Sample Quality)")
    expect_identical(qcUndoLabel(uxFakeManager("raw_data_s4")), "Nothing to undo on this tab")
    expect_identical(qcUndoLabel(uxFakeManager(c("raw_data_s4", "something_else"))), "Undo last step")
    # S-1: the Q-value tab goes back to the imported data, whatever the head
    expect_identical(qcUndoLabel(uxFakeManager(uxHistory), function(history) "raw_data_s4"),
        "Undo 4 steps (back to the imported data)")
    expect_identical(qcUndoLabel(uxFakeManager("raw_data_s4"), function(history) "raw_data_s4"), "Nothing to undo on this tab")
    # IQ Protein Rollup before the rollup has run: the target is the head, so there is nothing to undo
    expect_identical(qcUndoLabel(uxFakeManager(c(uxHistory, "imputed")), iqRollupRevertTarget), "Nothing to undo on this tab")
    expect_identical(qcUndoLabel(uxFakeManager(c(uxHistory, "imputed", "protein_s4_created")), iqRollupRevertTarget),
        "Undo last step (IQ Protein Rollup)")
})

test_that("the undo stops at the saved design: the empty initial state is not offered", {
    for (design in c("raw_data_s4", "protein_s4_initial")) {
        manager <- uxFakeManager(c("initial", design))
        expect_identical(qcUndoLabel(manager), "Nothing to undo on this tab")
        expect_null(qcUndoConfirmText(manager))
    }
    expect_identical(qcUndoLabel(uxFakeManager(c("initial", "raw_data_s4", "qvalue_filtered"))), "Undo last step (Q-Value Filter)")
})

test_that("A1: the confirmation names and counts every state the undo discards", {
    manager <- uxFakeManager(uxHistory)
    expect_identical(qcUndoConfirmText(manager), paste0("Undo Sample Quality? The table goes back to how it was after ",
        "Intensity Filter."))
    qvalue <- qcUndoConfirmText(manager, function(history) "raw_data_s4")
    expect_identical(qvalue, paste0("This undoes 4 steps (Q-Value Filter, Precursor Rollup, Intensity Filter, ",
        "Sample Quality). The table goes back to the imported data."))
    expect_null(qcUndoConfirmText(uxFakeManager("raw_data_s4")))
    # S-2: after normalisation the question counts the normalisation-tab states too
    normalised <- uxFakeManager(c(uxHistory, "imputed", "protein_s4_created", "normalized", "ruv_corrected", "correlation_filtered"))
    expect_match(qcUndoConfirmText(normalised, function(history) "raw_data_s4"), "^This undoes 9 steps \\(.*Normalisation, RUV correction, Correlation Filter\\)")
    rollup <- qcUndoConfirmText(normalised, iqRollupRevertTarget)
    expect_match(rollup, "^This undoes 4 steps \\(IQ Protein Rollup, Normalisation, RUV correction, Correlation Filter\\)\\. The table goes back to how it was after Imputation\\.")
    expect_identical(qcUndoConfirmText(uxFakeManager(c("raw_data_s4", "mystery", "other")), function(h) "raw_data_s4"),
        "This undoes 2 steps. The table goes back to the imported data.")
})

test_that("S-3: the text after an undo names the step, not the internal state", {
    expect_identical(qcUndoDoneText("sample_filtered"), "Undone. The table is now at: Sample Quality.")
    expect_identical(qcUndoDoneText("raw_data_s4"), "Undone. The table is now at: the imported data.")
    expect_identical(qcUndoDoneText("imported"), "Undone. The table is back at the previous step.")
})

test_that("A1: a Revert press asks first; only the confirmation undoes", {
    undone <- 0L
    modal <- 0L
    testthat::local_mocked_bindings(showModal = function(...) modal <<- modal + 1L, removeModal = function(...) invisible(NULL),
        .package = "shiny")
    workflow <- shiny::reactiveValues(state_manager = uxFakeManager(uxHistory))
    shiny::testServer(function(input, output, session) {
        installQcUndoGuard(input, "revert_x", workflow, undo = function() undone <<- undone + 1L)
    }, {
        session$setInputs(revert_x = 1)
        expect_identical(modal, 1L)
        expect_identical(undone, 0L)
        session$setInputs(revert_x_confirm = 1)
        expect_identical(undone, 1L)
        # N-2: a head that moved while the question was open is not undone
        session$setInputs(revert_x = 2)
        workflow$state_manager <- uxFakeManager(c(uxHistory, "imputed"))
        session$setInputs(revert_x_confirm = 2)
        expect_identical(undone, 1L)
    })
})

uxApplied <- function(history, state) {
    workflow <- list(state_manager = uxFakeManager(history))
    testthat::local_mocked_bindings(usesDIAReferenceStates = function(manager) TRUE, .package = "MultiScholaR")
    tryCatch(assertQcStepNotApplied(workflow, state), error = function(e) e)
}

test_that("A12: the already-done refusal names the current step and the undo presses", {
    error <- uxApplied(uxHistory, "intensity_filtered")
    expect_s3_class(error, "prot_qc_step_applied")
    expect_identical(conditionMessage(error), paste0("Intensity Filter is already done; its result is on its tab. ",
        "The table is now at: Sample Quality. To redo it, press \"Undo last step\" 2 times, then apply it and the ",
        "later steps again."))
    expect_match(conditionMessage(uxApplied(uxHistory, "sample_filtered")), "press \"Undo last step\" 1 time,", fixed = TRUE)
    # N-5: Q-Value Filter undoes everything in one press on its own tab
    expect_identical(conditionMessage(uxApplied(uxHistory, "qvalue_filtered")), paste0("Q-Value Filter is already done; ",
        "its result is on its tab. The table is now at: Sample Quality. To redo it, press \"Undo\" on its own tab ",
        "(one press undoes it and everything after it), then apply it and the later steps again."))
})

test_that("A12: the managed apply shows the refusal as a warning, not as an error", {
    seen <- new.env()
    seen$types <- character()
    seen$text <- character()
    testthat::local_mocked_bindings(showNotification = function(ui, ..., type = "default") {
        seen$types <- c(seen$types, type)
        seen$text <- c(seen$text, as.character(ui))
        invisible(NULL)
    }, .package = "shiny")
    testthat::local_mocked_bindings(usesDIAReferenceStates = function(manager) TRUE,
        withDIAStateScope = function(manager, operation) operation(), .package = "MultiScholaR")
    workflow <- list(state_manager = uxFakeManager(uxHistory))
    expect_false(protQcManagedApplyAllowed(workflow, "peptide intensity filter", "intensity_filtered", NULL, head = FALSE))
    expect_identical(seen$types, "warning")
    expect_false(grepl("Error applying", seen$text))
    expect_match(seen$text, "The table is now at: Sample Quality", fixed = TRUE)
})

uxManagedTimeout <- function() {
    seen <- new.env(parent = emptyenv())
    seen$types <- character()
    seen$text <- character()
    seen$released <- NULL
    seen$alt <- NULL
    manager <- uxFakeManager(uxHistory)
    workflow_data <- shiny::reactiveValues(state_manager = manager)
    ui <- list(label = "sample quality filter", text = "result", plot = "plot", ack = "ack",
        notification = "working", step_label = "6_sample_filtered", plot_identity = function(id) seen$alt <- id)
    clock <- 0
    testthat::local_mocked_bindings(proc.time = function() { clock <<- clock + 100; c(elapsed = clock) }, .package = "base")
    testthat::local_mocked_bindings(
        workflowSessionApplication = function(session) list(),
        beginWorkflowGUIAction = function(...) { reservation <- new.env(); reservation$closed <- FALSE; reservation$id <- "gui-1"; reservation },
        finishWorkflowGUIAction = function(reservation, status, ...) { seen$released <- status; reservation$closed <- TRUE },
        usesWorkflowReferenceStates = function(manager) TRUE,
        withWorkflowStateScope = function(manager, operation) operation(),
        newWorkflowExecutionController = function(manager, application) list(manager = manager, job = NULL,
            application = list(config = list(policy = workflowExecutionPolicy()))),
        runWorkflowAction = function(...) "wfx-ux",
        workflowManagedCompletionContext = function(...) NULL,
        getWorkflowStateReference = function(manager) "reference",
        pollWorkflowAction = function(owner) list(status = "complete"),
        resumeWorkflowAction = function(...) "accepted",
        .package = "MultiScholaR")
    testthat::local_mocked_bindings(
        showNotification = function(ui, ..., type = "default") {
            seen$types <- c(seen$types, type)
            seen$text <- c(seen$text, paste(as.character(ui), collapse = " "))
            invisible(NULL)
        },
        removeNotification = function(...) invisible(NULL), .package = "shiny")
    testthat::local_mocked_bindings(log_error = function(...) invisible(NULL), log_info = function(...) invisible(NULL),
        .package = "logger")
    shiny::testServer(function(input, output, session) {
        step <- installWorkflowManagedStep(session, input, workflow_data, "sample_filter", NULL, ui,
            function(result) NULL, read_result = function(...) list(resultText = paste("Sample Quality Applied Successfully\n", "=========================================\n", "Proteins remaining: 4210\n", "Samples remaining: 12\n"),
                stateReference = list(entity_id = "e1")))
        seen$step <- step
    }, {
        shiny::isolate(seen$step$apply(list(a = 1)))
        for (i in 1:6) session$flushReact()
        seen$active <- shiny::isolate(seen$step$active())
    })
    seen
}

test_that("A2: a step that finishes on another tab is released with a notice, not an error", {
    seen <- uxManagedTimeout()
    expect_false("error" %in% seen$types)
    expect_true(any(grepl("^Sample quality filter has finished and its result is saved. If its figure is not shown, open its tab; you do not need to run it again.$", seen$text)))
    expect_null(seen$active)
    expect_identical(seen$released, "browser_ack_timeout")
})

test_that("A40: the figure alt text is a plain summary and is what the browser check compares", {
    seen <- uxManagedTimeout()
    expect_false(grepl("^[0-9a-f]{64}$", seen$alt))
    expect_identical(seen$alt, "Sample quality filter: Proteins remaining: 4210")
    action <- list(reservation = list(id = "gui-1"), content_id = strrep("a", 64L), expected_text = "x", plot_alt = seen$alt)
    payload <- workflowManagedReadyPayload(function(id) id, action, list(ack = "ack", text = "result", plot = "plot"))
    expect_identical(payload$plot_identity, seen$alt)
    # S-4: the first line with a number, no internal names, a plain figure name when no line has one
    expect_identical(workflowManagedPlotAlt("IQ protein rollup", paste("IQ Protein Rollup & S4 Object Creation Completed Successfully\n",
        "====\n", "Proteins quantified: 3100\n")), "IQ protein rollup: Proteins quantified: 3100")
    expect_identical(workflowManagedPlotAlt("limpa DPC quantification", "Completed Successfully\n"), "Limpa DPC quantification figure")
    expect_identical(payload$content_id, strrep("a", 64L))
})
