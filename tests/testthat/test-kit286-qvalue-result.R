# KIT-286 (K286-28, the V4L declaration): the Q-value step's worker value carries the per-protein progress table once.
# `computeDIAReferenceQvalue` returned the accumulator's counts as well as the same table under `summary`
# (R/utils_workflow_dia_state.R:2974-2982), so at 40,000 groups with entries of about 40 characters the value was charged
# twice against the 8 MiB hand-back bound (J2, V4L). Only `summary` is used downstream: the controller's finishing step
# (`finishDIAReferenceQvalueStep`) reads no counts at all; the counts product is saved by the compute half
# (`summarizeSavedDIAFiltering`) and rooted through the checkpoint's dependencies. Written before the change: the first
# expectation of T1 fails on the old code by value (a `counts` element is present); T2 passes on both, guarding that the
# Q-value step still commits without it. The file reports 12 testthat warnings (6 in each test): they are the kernel's own
# messages "Parameter '...' not found under 'srlQvalueProteotypicPeptideClean' in global config list 'config_list'. Adding it.",
# printed because the private configuration the kernel seeds from the saved state's (empty) configuration has no such section
# (R/utils_workflow_dia_state.R, `updateConfigParameter`); the same lines appear in every chain's Q-value step. Harmless.

kit286QvalueFixture <- function(env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    object <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    utils::capture.output(config <- readConfigFile(system.file("config", "config.ini", package = "MultiScholaR"),
        create_workers = FALSE))
    config$globalParameters$workflow_type <- "DIA"
    config$fixture <- object@args$fixture
    object@args <- config
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit286-qvalue", "DIA"),
        WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    suppressMessages(manager$saveState("raw_data_s4", object, list(), "kit286 fixture"))
    manager
}

kit286QvalueValue <- function(manager) {
    parameters <- list(qvalue_threshold = 0.01, global_qvalue_threshold = 0.01, global_pg_qvalue_threshold = 0.01,
        proteotypic_only = TRUE, confidence_provenance_mode = "diann_main_report")
    suppressMessages(withWorkflowStateScope(manager, function() computeDIAReferenceQvalue(manager,
        getDIAStateReference(manager), parameters, worker_cap = 12 * 1024^3, variant = "streamed")))
}

test_that("T1: the Q-value step's value carries the per-protein table once, under summary, with no counts element", {
    value <- kit286QvalueValue(kit286QvalueFixture())
    expect_false("counts" %in% names(value))
    expect_s3_class(value$summary, "DIAFilteringSummary")
    expect_gt(nrow(value$summary$peptides_per_protein), 0L)
})

test_that("T2: the Q-value step still commits from the value without a counts element", {
    manager <- kit286QvalueFixture()
    value <- kit286QvalueValue(manager)
    value$counts <- NULL
    workflow <- newWorkflowCompletionWorkflow(manager, NULL)
    suppressMessages(withWorkflowStateScope(manager, function() finishDIAReferenceQvalueStep(workflow, value)))
    expect_identical(manager$current_state, "qvalue_filtered")
})
