# Probe (not for merging): digests of every table the default route saves, to compare base and head.
library(testthat)

probeQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# Two groups of four runs; isoform rows that the clean-up merges, sparse rows the filters decide on.
probeObject <- function() {
    set.seed(129L)
    design <- data.frame(Run = paste0("R", 1:8), group = rep(c("control", "treated"), each = 4L),
        replicates = paste0("R", 1:8), stringsAsFactors = FALSE)
    ids <- c(sprintf("P%03d", 1:80), sprintf("P%03d-2", 1:15))
    values <- matrix(20 + stats::rnorm(length(ids) * 8L), length(ids), 8L, dimnames = list(NULL, design$Run))
    values[sample(length(values), 170L)] <- NA
    values[70:74, 5:8] <- NA
    values[75:77, ] <- NA
    table <- data.frame(Protein.Ids = ids, values, check.names = FALSE, stringsAsFactors = FALSE)
    ProteinQuantitativeData(protein_quant_table = table, design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = ids, stringsAsFactors = FALSE),
        args = list(globalParameters = list(workflow_type = "LFQ")))
}

probeFasta <- function() {
    ids <- c(sprintf("P%03d", 1:80), sprintf("P%03d-2", 1:15))
    data.frame(database_id = ids, gene_name = paste0("G", sub("-2", "", ids)), cleaned_acc = sub("-2", "", ids),
        protein_evidence = 1, status = "reviewed", is_isoform = ifelse(grepl("-2", ids), "Isoform", "Canonical"),
        isoform_num = ifelse(grepl("-2", ids), 2L, 0L), seq_length = 100L, annotation_score = 5, stringsAsFactors = FALSE)
}

test_that("probe: digests of the saved tables of the protein QC route at the start values", {
    for (type in c("LFQ", "TMT", "DIA")) for (method in c("mean", "median", "sum")) {
        root <- withr::local_tempdir()
        manager <- newDIAStateAdapter(newWorkflowEntityStore(root, paste0("probe-", type, method), type),
            WorkflowState$new(audit_enabled = FALSE))
        manager$.context$reference_states <- TRUE
        manager$setWorkflowType(type)
        paths <- list(protein_qc_dir = file.path(root, "pqc"), time_dir = file.path(root, "time"))
        for (path in paths) dir.create(path, showWarnings = FALSE)
        manager$.context$experiment_paths <- paths
        setDIAStepProvenance(manager, "design_builder",
            fixed = list(pivot = "protein x run", transform = "log2(x); 0 missing"))
        manager$saveState("protein_s4_initial", probeObject(), list(), "design")
        workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list())))
        step <- function(run) probeQuiet(withDIAStateScope(manager, function()
            finishDIAReferenceProteinStep(workflow, run(), publish = FALSE)))
        reference <- function() getDIAStateReference(manager)
        show <- function(state) {
            object <- manager$getState(state)
            for (slot in c("protein_quant_table", "protein_id_table", "design_matrix")) {
                message("PROBE ", type, " ", method, " ", state, " ", slot, " rows=", nrow(methods::slot(object, slot)),
                    " ", digest::digest(as.data.frame(methods::slot(object, slot)), algo = "sha256"))
            }
        }
        step(function() computeDIAReferenceAccessionCleanup(manager, reference(),
            list(delimiter = ";", aggregation_method = method), seqinr = probeFasta()))
        show("protein_accession_cleaned")
        step(function() computeDIAReferenceProteinIntensityFilter(manager, reference(), list(strict_mode = FALSE,
            min_reps_per_group = 2L, min_groups = 2L, proteins_intensity_cutoff_percentile = 1)))
        show("protein_intensity_filtered")
        step(function() computeDIAReferenceProteinDuplicateRemoval(manager, reference(), list(aggregation_method = "mean")))
        show("duplicates_removed")
        probeQuiet(completeDIAProteinAction(workflow, computeDIAReferenceProteinReplicateFilter(manager, reference(),
            list(grouping_variable = "group", parallel_cores = 1L)), publish = FALSE))
        show("protein_replicate_filtered")
        closeDIAStateAdapter(manager)
    }
    expect_true(TRUE)
})
