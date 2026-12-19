# U-1: a commit of the head onto its own name (the DA step's arguments, the formula box, a second correlation Apply or
# Skip) makes the head's record name the head as its own previous state. The proteomics integration input's lineage walk stopped there and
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

u1Owner <- function(root) {
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit061", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    manager$setWorkflowType("DIA")
    manager$.context$reference_states <- TRUE
    manager
}

# The classic route with RUV applied, up to the correlation filter (one sample dropped): the K061 fixture.
u1RuvFixture <- function(manager) {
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
    list(protein = protein, normalised = normalised, filtered = filtered)
}

# The head's record committed again on the head, as `runDIAReferenceCorrelation` does for a second Apply or Skip.
u1CorrelationAgain <- function(manager, threshold) {
    record <- readDIAStateMetadata(manager)
    config <- record$config
    config$min_pearson_correlation_threshold <- threshold
    commitDIAReferenceState(manager, manager$current_state, record$data, config, record$description)
}

u1ExpectRuvWritten <- function(manager, root, fixture) {
    expect_warning(dir <- u1SummarySave(manager, root), class = "integration_input_removed_factors_undetermined")
    input <- readIntegrationInput(dir)
    manifest <- input$manifest
    expect_identical(manifest$correction$state, "ruv_corrected")
    expect_identical(manifest$correction$id, "C1")
    expect_true(input$views$proteomics$corrected)
    expect_identical(manifest$normalisation$source$entity_id, getDIAStateReference(manager, "protein_replicate_filtered")$entity_id)
    expected <- fixture$filtered@protein_quant_table
    names(expected)[[1]] <- "feature_id"
    expect_identical(integrationInputMatrix(dir, "proteomics", input, "ruv_corrected"), expected)
    uncorrected <- fixture$normalised@protein_quant_table[names(fixture$filtered@protein_quant_table)]
    names(uncorrected)[[1]] <- "feature_id"
    expect_identical(integrationInputMatrix(dir, "proteomics", input), uncorrected)
}

test_that("U-1: after the formula box (as the DA step) re-commits the head, the classic RUV route still writes its correction and both matrices", {
    root <- withr::local_tempdir()
    manager <- u1Owner(root)
    withr::defer(closeDIAStateAdapter(manager))
    fixture <- u1RuvFixture(manager)
    commitDIADesignFormula(manager, "~ 0 + group")
    expect_identical(readDIAStateMetadata(manager)$previous_state, "correlation_filtered")
    u1ExpectRuvWritten(manager, root, fixture)
})

test_that("U-1: after a second correlation Apply re-commits the head, the classic RUV route still writes its correction and both matrices", {
    root <- withr::local_tempdir()
    manager <- u1Owner(root)
    withr::defer(closeDIAStateAdapter(manager))
    fixture <- u1RuvFixture(manager)
    u1CorrelationAgain(manager, 0.6)
    expect_identical(readDIAStateMetadata(manager)$previous_state, "correlation_filtered")
    u1ExpectRuvWritten(manager, root, fixture)
})

test_that("U-1: a history that holds both normalisation modes (before KIT-279) is not stepped through: no correction is written", {
    root <- withr::local_tempdir()
    manager <- u1Owner(root)
    withr::defer(closeDIAStateAdapter(manager))
    fixture <- u1RuvFixture(manager)
    # The RUV run is skipped on a later normalisation: its table is only normalised, and the correlation filter reads it.
    skipped <- fixture$protein
    skipped@protein_quant_table[setdiff(names(skipped@protein_quant_table), skipped@protein_id_column)] <-
        fixture$normalised@protein_quant_table[setdiff(names(fixture$normalised@protein_quant_table), fixture$normalised@protein_id_column)]
    manager$saveState("normalized", skipped, list(norm_method = "cyclicloess", ruv_mode = "skip", ruv_applied = FALSE), "skip")
    filtered <- skipped
    filtered@protein_quant_table <- filtered@protein_quant_table[, names(filtered@protein_quant_table) != "run_0005"]
    filtered@design_matrix <- filtered@design_matrix[filtered@design_matrix$Run != "run_0005", ]
    manager$saveState("correlation_filtered", filtered, list(min_pearson_correlation_threshold = 0.5), "correlation")
    u1CorrelationAgain(manager, 0.6)
    expect_identical(readDIAStateMetadata(manager)$previous_state, "correlation_filtered")
    # The history as an earlier build kept it: both modes in it, the head last.
    context <- manager$.context
    snapshot <- context$snapshot
    snapshot$state_history <- as.list(c("protein_replicate_filtered", "normalized", "ruv_corrected", "correlation_filtered"))
    withDIAStateScope(manager, function() publishDIAStateHead(context, snapshot))
    expect_identical(diaStateHistory(manager), c("protein_replicate_filtered", "normalized", "ruv_corrected", "correlation_filtered"))

    dir <- suppressWarnings(u1SummarySave(manager, root))
    input <- readIntegrationInput(dir)
    expect_null(input$manifest$correction)
    expect_false(isTRUE(input$views$proteomics$corrected))
    expected <- filtered@protein_quant_table
    names(expected)[[1]] <- "feature_id"
    expect_identical(integrationInputMatrix(dir, "proteomics", input), expected)
})
