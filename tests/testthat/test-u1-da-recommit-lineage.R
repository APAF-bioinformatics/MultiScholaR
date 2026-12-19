# U-1: the DA step commits its arguments onto the head (`commitDIADaArguments`, the formula box likewise), so the head's
# record names the head as its own previous state. The proteomics integration input's lineage walk stopped there and
# found no RUV state: it wrote the RUV-corrected matrix as the data set's own, with no correction block.

u1SummarySave <- function(manager, root) {
    workflow <- list2env(list(state_manager = manager, contrasts_tbl = NULL, config_list = NULL))
    paths <- list(source_dir = file.path(root, "scripts", "proteomics"), integration_dir = file.path(root, "integration"),
        base_dir = root)
    dir.create(paths$source_dir, recursive = TRUE, showWarnings = FALSE)
    failure <- NULL
    saveWorkflowSummaryParameters(omicGuiConfig("proteomics")$summary, workflow,
        projectDirs = list(proteomics = paths), omicType = "proteomics", label = "kit061", description = "d",
        notify = function(message, ...) NULL, done = function(value) NULL,
        failed = function(error) failure <<- error, createWorkflowArgsFn = function(...) "study_parameters.txt",
        writeAnalysisRecordFn = function(...) NULL, catFn = function(...) NULL)
    if (!is.null(failure)) stop(failure)
    file.path(paths$integration_dir, "proteomics")
}

test_that("U-1: after the DA step re-commits the head, the classic RUV route still writes its correction and both matrices", {
    root <- withr::local_tempdir()
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit061", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    manager$setWorkflowType("DIA")
    manager$.context$reference_states <- TRUE
    withr::defer(closeDIAStateAdapter(manager))
    protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    controls <- seq_len(nrow(protein@protein_quant_table)) <= 7L
    normalised <- protein
    samples_all <- setdiff(names(normalised@protein_quant_table), normalised@protein_id_column)
    normalised@protein_quant_table[samples_all] <- normalised@protein_quant_table[samples_all] - 0.5
    manager$saveState("protein_replicate_filtered", normalised, list(), "normalised stand-in")
    product <- saveDIAStateValue(manager$.context, list(best_k = 3, controls = controls, percentage = 5,
        parameters = list(grouping = "group"), normalized = getDIAStateReference(manager, "protein_replicate_filtered")),
        "normalization-science", codec = "rds")
    checkpoint <- checkpointDIAExecutionResult(manager, protein)
    checkpoint$products <- list(normalization_science = product)
    commitDIAReferenceState(manager, "ruv_corrected", checkpoint, list(norm_method = "cyclicloess", ruv_mode = "automatic",
        ruv_k = 3, percentage_as_neg_ctrl = 5), "ruv")
    filtered <- protein
    filtered@protein_quant_table <- filtered@protein_quant_table[, names(filtered@protein_quant_table) != "run_0005"]
    filtered@design_matrix <- filtered@design_matrix[filtered@design_matrix$Run != "run_0005", ]
    manager$saveState("correlation_filtered", filtered, list(min_pearson_correlation_threshold = 0.5), "correlation")
    # The DA step, as `commitDIADaArguments` does it: the head's record committed again on the head.
    state_record <- readDIAStateMetadata(manager)
    commitDIAReferenceState(manager, manager$current_state, state_record$data, state_record$config, state_record$description)
    expect_identical(readDIAStateMetadata(manager)$previous_state, "correlation_filtered")

    expect_warning(dir <- u1SummarySave(manager, root), class = "integration_input_removed_factors_undetermined")
    input <- readIntegrationInput(dir)
    manifest <- input$manifest
    expect_identical(manifest$correction$state, "ruv_corrected")
    expect_identical(manifest$correction$id, "C1")
    expect_true(input$views$proteomics$corrected)
    expect_identical(manifest$normalisation$source$entity_id, getDIAStateReference(manager, "protein_replicate_filtered")$entity_id)
    expected <- filtered@protein_quant_table
    names(expected)[[1]] <- "feature_id"
    expect_identical(integrationInputMatrix(dir, "proteomics", input, "ruv_corrected"), expected)
    uncorrected <- normalised@protein_quant_table[names(filtered@protein_quant_table)]
    names(uncorrected)[[1]] <- "feature_id"
    expect_identical(integrationInputMatrix(dir, "proteomics", input), uncorrected)
})
