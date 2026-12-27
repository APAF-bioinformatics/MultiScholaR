# F-4 (audit of fix-u1-da-recommit): a proteomics step committed again onto its own state (the formula box, the DA
# arguments, a second correlation Apply or Skip) named its own result as its input in analysis_record.json. Its input is
# the step before it. Lipidomics and metabolomics tables keep their steps, so each press names the table it read.

recordSelfInputManager <- function(root, route) {
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "self-input", route), WorkflowState$new(audit_enabled = FALSE))
    manager$setWorkflowType(route)
    manager$.context$reference_states <- TRUE
    manager
}

recordSelfInputStep <- function(record, state) Filter(function(step) identical(step$state, state), record$steps)[[1L]]

for (route in c("DIA", "LFQ", "TMT")) test_that(paste("F-4:", route, "a proteomics head committed again on itself takes the step before it as its input"), {
    manager <- recordSelfInputManager(withr::local_tempdir(), route)
    withr::defer(closeDIAStateAdapter(manager))
    protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    manager$saveState("protein_replicate_filtered", protein, list(), "filtered")
    manager$saveState("ruv_corrected", protein, list(norm_method = "cyclicloess", ruv_mode = "automatic", ruv_k = 3), "ruv")
    manager$saveState("correlation_filtered", protein, list(min_pearson_correlation_threshold = 0.5), "correlation")
    commitDIADesignFormula(manager, "~ 0 + group")
    expect_identical(readDIAStateMetadata(manager)$previous_state, "correlation_filtered")

    record <- buildWorkflowAnalysisRecord(manager)
    ruv <- recordSelfInputStep(record, "ruv_corrected")
    correlation <- recordSelfInputStep(record, "correlation_filtered")
    expect_identical(unlist(correlation$input_entity_ids), ruv$result_entity_id)
    expect_false(identical(unlist(correlation$input_entity_ids), correlation$result_entity_id))
})

test_that("F-4: the same on DIA_LIMPA", {
    manager <- recordSelfInputManager(withr::local_tempdir(), "DIA_LIMPA")
    withr::defer(closeDIAStateAdapter(manager))
    protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    manager$saveState("protein_replicate_filtered", protein, list(), "filtered")
    manager$saveState("correlation_filtered", protein, list(min_pearson_correlation_threshold = 0.5), "correlation")
    manager$saveState("ruv_covariates", protein, list(), "covariates")
    commitDIADesignFormula(manager, "~ 0 + group")

    record <- buildWorkflowAnalysisRecord(manager)
    correlation <- recordSelfInputStep(record, "correlation_filtered")
    covariates <- recordSelfInputStep(record, "ruv_covariates")
    expect_identical(unlist(covariates$input_entity_ids), correlation$result_entity_id)
})

test_that("F-4: a history holding both normalized and ruv_corrected keeps the recorded self-reference", {
    manager <- recordSelfInputManager(withr::local_tempdir(), "DIA")
    withr::defer(closeDIAStateAdapter(manager))
    protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    manager$saveState("protein_replicate_filtered", protein, list(), "filtered")
    manager$saveState("normalized", protein, list(), "normalised")
    manager$saveState("ruv_corrected", protein, list(norm_method = "cyclicloess", ruv_mode = "automatic", ruv_k = 3), "ruv")
    manager$saveState("correlation_filtered", protein, list(min_pearson_correlation_threshold = 0.5), "correlation")
    manager$state_history <- c("protein_replicate_filtered", "normalized", "ruv_corrected", "correlation_filtered")
    commitDIADesignFormula(manager, "~ 0 + group")

    correlation <- recordSelfInputStep(buildWorkflowAnalysisRecord(manager), "correlation_filtered")
    expect_identical(unlist(correlation$input_entity_ids), correlation$result_entity_id)
})

for (class in c("lipid", "metab")) {
    test_that(paste("F-4:", class, "a correlation filter applied again is listed twice, the second reading the first's table"), {
        skip_if_not(workflowOwnerCapable())
        root <- withr::local_tempdir()
        journey <- kit172Journey(root, kit172Object(kit172Values(172001L)$values, class), class, da = FALSE)
        withr::defer(try(closeDIAStateAdapter(journey$owner), silent = TRUE))
        config <- journey$fixture$workflow$config_list
        suppressWarnings(suppressMessages({
            runWorkflowOmicsReferenceCorrelation(journey$binding, journey$owner, "group", 0.95, config)
            runWorkflowOmicsReferenceCorrelation(journey$binding, journey$owner, "group", 0.9, config)
        }))
        record <- buildWorkflowAnalysisRecord(journey$owner)
        selections <- Filter(function(step) identical(step$state, paste0(journey$prefix, "_correlation_filtered")), record$steps)
        expect_length(selections, 2L)
        expect_identical(unlist(selections[[2L]]$input_entity_ids), selections[[1L]]$result_entity_id)
        # Both thresholds are recorded, so there is nothing to warn about.
        expect_null(workflowReplayCorrelationStatement(record, NULL))
    })
}
