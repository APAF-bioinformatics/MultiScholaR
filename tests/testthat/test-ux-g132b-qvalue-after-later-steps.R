# G1-32 follow-on: after "Go on without it" the Q-value filter can still be applied. It works on the imported table and
# the steps done after import are then to be applied again.

g132bFixture <- function(route, env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    object <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    utils::capture.output(config <- readConfigFile(system.file("config", "config.ini", package = "MultiScholaR"),
        create_workers = FALSE))
    config$globalParameters$workflow_type <- route
    config$fixture <- object@args$fixture
    object@args <- config
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "g132b", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType(route)
    suppressMessages(manager$saveState("raw_data_s4", object, list(), "g132b fixture"))
    newWorkflowCompletionWorkflow(manager, NULL)
}

g132bQvalue <- function(workflow) {
    suppressMessages(withWorkflowStateScope(workflow$state_manager, function()
        runPeptideQvalueApplyStep(workflow, 0.01, 0.01, TRUE)))
}

g132bRollup <- function(workflow) {
    suppressMessages(withWorkflowStateScope(workflow$state_manager, function() runPeptideRollupApplyStep(workflow)))
}

g132bHistory <- function(workflow) setdiff(as.character(unlist(workflow$state_manager$getHistory())), "initial")

test_that("the Q-value filter runs after a later step, on the imported table, and names what to apply again", {
    for (route in c("DIA", "DIA_LIMPA")) {
        direct <- g132bQvalue(g132bFixture(route))
        workflow <- g132bFixture(route)
        g132bRollup(workflow)
        expect_identical(g132bHistory(workflow), c("raw_data_s4", "precursor_rollup"), info = route)
        result <- g132bQvalue(workflow)
        expect_identical(g132bHistory(workflow), c("raw_data_s4", "qvalue_filtered"), info = route)
        expect_identical(result$filteringSummary, direct$filteringSummary, info = route)
        expect_identical(result$resultText, paste0(direct$resultText, "\nThe filter was applied to the imported table. ",
            "Apply these steps again: Precursor Rollup."), info = route)
        g132bRollup(workflow)
        expect_identical(g132bHistory(workflow), c("raw_data_s4", "qvalue_filtered", "precursor_rollup"), info = route)
    }
})

test_that("the background worker takes the imported table for that filter, and only for that filter", {
    workflow <- g132bFixture("DIA")
    g132bRollup(workflow)
    manager <- workflow$state_manager
    imported <- list(state = getWorkflowStateReference(manager, "raw_data_s4"))
    expect_null(assertWorkflowActionInputSelected("peptide_qvalue_filter", manager, imported))
    expect_error(assertWorkflowActionInputSelected("precursor_rollup", manager, imported),
        class = "workflow_execution_stale")
})

# The tab itself: what was made with the replaced steps is set aside, as after an Undo.
test_that("a late Q-value filter marks the later steps as to do again and tells their pages", {
    for (route in c("DIA", "DIA_LIMPA")) {
        workflow <- g132bFixture(route)
        g132bRollup(workflow)
        manager <- workflow$state_manager
        suppressMessages(manager$saveState("normalized", manager$getState("raw_data_s4"), list(), "g132b normalised"))
        done <- list(setup_import = "complete", design_matrix = "complete", quality_control = "complete",
            normalization = "complete", differential_expression = "complete", enrichment_analysis = "complete",
            session_summary = "complete")
        bus <- do.call(shiny::reactiveValues, c(as.list(workflow), list(tab_status = done)))
        testthat::local_mocked_bindings(updatePeptideQvalueOutputs = function(...) invisible(NULL))
        shiny::testServer(mod_prot_qc_peptide_qvalue_server,
            args = list(workflow_data = bus, omic_type = "proteomics", experiment_label = "g132b"), {
                suppressMessages(session$setInputs(apply_qvalue_filter = 1L))
            })
        expect_identical(g132bHistory(workflow), c("raw_data_s4", "qvalue_filtered"), info = route)
        expect_identical(unlist(shiny::isolate(bus$tab_status)), c(setup_import = "complete",
            design_matrix = "complete", quality_control = "pending", normalization = "disabled",
            differential_expression = "disabled", enrichment_analysis = "disabled", session_summary = "disabled"),
            info = route)
        expect_identical(shiny::isolate(bus$analysis_undone$steps), c("normalization", "differential_expression",
            "enrichment_analysis", "session_summary"), info = route)
    }
})

test_that("a Q-value filter applied in its own place leaves the step marks as they are", {
    workflow <- g132bFixture("DIA")
    done <- list(quality_control = "pending", normalization = "disabled")
    bus <- do.call(shiny::reactiveValues, c(as.list(workflow), list(tab_status = done)))
    testthat::local_mocked_bindings(updatePeptideQvalueOutputs = function(...) invisible(NULL))
    shiny::testServer(mod_prot_qc_peptide_qvalue_server,
        args = list(workflow_data = bus, omic_type = "proteomics", experiment_label = "g132b"), {
            suppressMessages(session$setInputs(apply_qvalue_filter = 1L))
        })
    expect_identical(g132bHistory(workflow), c("raw_data_s4", "qvalue_filtered"))
    expect_identical(shiny::isolate(bus$tab_status), done)
    expect_null(shiny::isolate(bus$analysis_undone))
})

test_that("a peptide step pressed after the protein rollup says where it belongs", {
    for (state in c("intensity_filtered", "replicate_filtered", "sample_filtered", "peptide_accession_cleaned")) {
        refusal <- tryCatch(assertPeptideStepBeforeRollup(state, c("raw_data_s4", "protein_s4_created")),
            error = identity)
        expect_s3_class(refusal, "prot_qc_step_applied")
        expect_match(conditionMessage(refusal), "belongs before the protein rollup (IQ Protein Rollup)", fixed = TRUE)
    }
    expect_match(tryCatch(assertPeptideStepBeforeRollup("sample_filtered", "protein_dpc_quant"),
        error = conditionMessage), "rollup (DPC Quantification)", fixed = TRUE)
    expect_true(assertPeptideStepBeforeRollup("sample_filtered", c("raw_data_s4", "precursor_rollup")))
    expect_true(assertPeptideStepBeforeRollup("qvalue_filtered", "protein_s4_created"))
    # The step itself, on a table that was rolled up: the plain refusal, not the reader's error.
    workflow <- g132bFixture("DIA")
    g132bRollup(workflow)
    manager <- workflow$state_manager
    suppressMessages(manager$saveState("protein_s4_created", manager$getState("raw_data_s4"), list(), "rolled up"))
    expect_error(suppressMessages(withWorkflowStateScope(manager, function()
        runPeptideReplicateApplyStep(workflow, "group"))), class = "prot_qc_step_applied")
})
