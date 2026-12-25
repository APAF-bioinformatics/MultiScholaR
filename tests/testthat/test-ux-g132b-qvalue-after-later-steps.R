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
