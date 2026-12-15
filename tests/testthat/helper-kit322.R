# KIT-322: the fixture and the chain of the supplied control list through the accession clean-up (tests and the T12b script).
# Functions only; nothing runs when this file loads.

kit322Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# The protein table as the import left it: key `Protein.Ids`, protein groups and isoform spellings (8 runs, two groups of four).
# `extra` rows are appended by the caller of `kit322Object()`.
kit322Keys <- function() c("P11111;P22222;P33333", "P44444-2", "P55555", "P66666;P77777", "P77777;P88888", "P13131;P24242",
    "P24242;P35353", "P10101", "P10101;P20202", "REV__P99999;CON__Q00001", "P12121;P34343", sprintf("Q%05d", 10001:10020))

# The FASTA table (`aa_seq_tbl_final`): the best-annotated accession of each group is the one the clean-up chooses.
kit322Fasta <- function(extra = character()) {
    best <- c("P11111", "P44444", "P55555", "P77777", "P24242", "P10101", "P12121", "P51515")
    others <- c("P22222", "P33333", "P66666", "P88888", "P13131", "P35353", "P20202", "P34343", "P52525")
    accessions <- unique(c(best, others, sprintf("Q%05d", 10001:10020), extra))
    data.frame(database_id = accessions, gene_name = paste0("G", accessions), cleaned_acc = accessions,
        protein_evidence = 3, status = "reviewed", is_isoform = "Canonical", isoform_num = 0L, seq_length = 100L,
        annotation_score = ifelse(accessions %in% best, 9, 1), stringsAsFactors = FALSE)
}

kit322Design <- function() data.frame(Run = paste0("R", 1:8), group = rep(c("A", "B"), each = 4L),
    replicates = rep(c("A", "B"), each = 4L), stringsAsFactors = FALSE)

# `sparse`: keys with a value in one run of each group only; `empty`: keys with no value at all.
kit322Object <- function(keys = kit322Keys(), sparse = character(), empty = c("REV__P99999;CON__Q00001", "P12121;P34343")) {
    design <- kit322Design()
    set.seed(322L)
    values <- 20 + matrix(stats::rnorm(length(keys) * 8L, 0, 0.6), length(keys), 8L, dimnames = list(keys, design$Run)) +
        seq_along(keys) / 10
    values[keys %in% empty, ] <- NA_real_
    for (key in sparse) {
        values[key, ] <- NA_real_
        values[key, c("R1", "R5")] <- 25
    }
    table <- data.frame(Protein.Ids = keys, values, row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
    ProteinQuantitativeData(protein_quant_table = table, design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = keys, stringsAsFactors = FALSE),
        args = list(globalParameters = list(workflow_type = "LFQ")))
}

# The 14 entries of the supplied list, in the import spelling (the ticket's T1 list).
kit322Listed <- function() c("P11111;P22222;P33333", "P44444-2", "P55555", "P66666;P77777", "P77777;P88888", "P13131;P24242",
    "P10101", "REV__P99999;CON__Q00001", "P12121;P34343", "P22222", "P00000", "Q10001", "Q10002", "Q10003")

kit322Manager <- function(object, env = parent.frame()) {
    root <- withr::local_tempdir(.local_envir = env)
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit-322", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), da_output_dir = file.path(root, "da"),
        publication_graphs_dir = file.path(root, "pub"), time_dir = file.path(root, "time"), results_dir = file.path(root, "res"))
    for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    manager$.context$experiment_paths <- paths
    manager$saveState("protein_raw_fixture", object, list(), "fixture")
    manager
}

# The registered steps on a saved state, as the in-process route runs them: accession clean-up, protein intensity filter,
# protein replicate filter (`listed` carried through all three), then, when `ruv`, the classic normalisation with RUV.
kit322Chain <- function(object, fasta, listed = NULL, ruv = FALSE, env = parent.frame(), cleanup_list = TRUE) {
    manager <- kit322Manager(object, env)
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list())))
    with_list <- function(parameters) if (length(listed)) c(parameters, list(protected_features = listed)) else parameters
    states <- list()
    keep <- function(name) states[[name]] <<- readDIAExecutionComponents(manager, getDIAStateReference(manager))
    step <- function(run) {
        value <- kit322Quiet(withDIAStateScope(manager, run))
        kit322Quiet(withDIAStateScope(manager, function() finishDIAReferenceProteinStep(workflow, value, publish = FALSE)))
        value
    }
    cleanup <- step(function() computeDIAReferenceAccessionCleanup(manager, getDIAStateReference(manager),
        if (cleanup_list) with_list(list(delimiter = ";", aggregation_method = "sum")) else list(delimiter = ";", aggregation_method = "sum"),
        seqinr = fasta))
    keep("cleaned")
    intensity <- step(function() computeDIAReferenceProteinIntensityFilter(manager, getDIAStateReference(manager),
        with_list(list(strict_mode = TRUE, min_reps_per_group = 1L, min_groups = 1L, proteins_intensity_cutoff_percentile = 1))))
    keep("intensity")
    replicate <- step(function() computeDIAReferenceProteinReplicateFilter(manager, getDIAStateReference(manager),
        with_list(list(grouping_variable = "group")), variant = "whole"))
    keep("replicate")
    out <- list(manager = manager, cleanup = cleanup, intensity = intensity, replicate = replicate, states = states)
    if (ruv) {
        parameters <- list(norm_method = "quantile", ruv_mode = "manual", auto_percentage_min = NULL, auto_percentage_max = NULL,
            separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1,
            grouping = "group", ruv_design = if (length(listed)) "supplied_controls" else "groups_all_features", ruv_k_rule = "user",
            ruv_k_seed = NULL, ruv_control_ids = listed)
        source <- getDIAStateReference(manager)
        run <- kit322Quiet(withDIAStateScope(manager, function() computeDIAReferenceNormalization(manager, source, parameters)))
        out$run <- run
        out$final <- kit322Quiet(withDIAStateScope(manager, function() readDIAExecutionComponents(manager, run$value$final)))
    }
    out
}

# A DIA-NN style table: the key `Protein.Group` is kept by the clean-up (no map). `Protein.Ids` use the FASTA's Q accessions.
kit322DiaObject <- function(empty = character()) {
    keys <- sprintf("PG%02d", 1:20)
    design <- kit322Design()
    set.seed(3220L)
    values <- 20 + matrix(stats::rnorm(20L * 8L, 0, 0.6), 20L, 8L, dimnames = list(NULL, design$Run)) + seq_along(keys) / 10
    values[keys %in% empty, ] <- NA_real_
    ProteinQuantitativeData(protein_quant_table = data.frame(Protein.Group = keys, values, check.names = FALSE, stringsAsFactors = FALSE),
        design_matrix = design, sample_id = "Run", group_id = "group", technical_replicate_id = "replicates",
        protein_id_column = "Protein.Group", protein_id_table = data.frame(Protein.Group = keys, Protein.Ids = sprintf("Q%05d", 10001:10020),
            stringsAsFactors = FALSE), args = list(globalParameters = list(workflow_type = "DIA")))
}
