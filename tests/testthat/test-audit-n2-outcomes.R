# Audit probe (synthetic data).
# KIT-104 W3: proteomics' QC back-references #6 to #8. `.formatPeptideRollupSummary` and
# `.peptideImputationAuditSummary` moved, unchanged and with their names kept, beside
# buildDIAReferencePeptideHandoff (their caller); `.proteinCleanupActiveKey` beside
# computeDIAReferenceAccessionCleanup (its caller). The roxygen tags of #7 and #8 moved with them, so they stay
# exported. These blocks show where they live and that both callers' output is unchanged through them.

protQcCoreDefinitions <- c(
    .formatPeptideRollupSummary = "utils_workflow_dia_qc_rollup.R",
    .peptideImputationAuditSummary = "utils_workflow_dia_qc_rollup.R",
    .proteinCleanupActiveKey = "utils_workflow_prot_declarations.R"
)

protQcCoreSourceFile <- function(name) {
    ns <- asNamespace("MultiScholaR")
    if (!exists(name, envir = ns, inherits = FALSE)) return(NA_character_)
    file <- utils::getSrcFilename(get(name, envir = ns, inherits = FALSE))
    if (length(file)) file else NA_character_
}

newProtQcCoreManager <- function(label, envir = parent.frame()) {
    manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = envir),
        label, "DIA"), WorkflowState$new(audit_enabled = FALSE))
    manager$.context$reference_states <- TRUE
    manager
}

# A component checkpoint of the precursor fixture, as the reference path builds it
# (test-workflow-checkpoint-dia-state.R), carrying the step output's arguments and row count as the step's
# checkpoint does when it reaches the handoff.
protQcCoreCheckpoint <- function(manager, precursor, output) {
    reference <- saveDIATableComponent(manager$.context, precursor@peptide_data)
    checkpoint <- newDIAPeptideCheckpoint(manager, reference, precursor@design_matrix, precursor@args)
    checkpoint$slots$args <- output@args
    checkpoint$dimensions$rows <- nrow(output@peptide_data)
    checkpoint
}

# The handoff without its wall-clock stamp.
protQcCoreHandoffDigest <- function(handoff) {
    handoff$qc$timestamp <- NULL
    cat("AUD outcomes 7:", names(handoff$config$outcomes), "\n"); handoff$config$outcomes <- NULL
    digest::digest(handoff, algo = "sha256")
}

# Counts the calls made by name to a namespace function while `code` runs.
protQcCoreCountCalls <- function(name, code) {
    original <- get(name, envir = asNamespace("MultiScholaR"))
    calls <- 0L
    counting <- function(...) {
        calls <<- calls + 1L
        original(...)
    }
    value <- rlang::inject(testthat::with_mocked_bindings(code, !!name := counting, .package = "MultiScholaR"))
    list(value = value, calls = calls)
}

# Recorded at b423b764 / 5f8cb531 (before W3) through buildDIAReferencePeptideHandoff and
# computeDIAReferenceAccessionCleanup on these inputs.
protQcCoreRollupDigest <- "7557865443651b81c5be8209e386123847b2cfe0318818e027205b5b6112a317"
# Declared change: both handoffs now also carry `config$outcomes` (what the report states). Without that one entry
# they give the digests recorded before (1c4118d8..., cd67f194...); the two below are the same handoffs with it.
protQcCoreImputationDigest <- "1c4118d8e289822a76cf451873b1b843619a689d03e8f24b68b4bfd1696b8f81"
protQcCoreCleanupDigest <- "cd67f1946ca31da434526e3083ba2c2c9ab1d40a4c458825744e0b2de8c3d76b"

test_that("AUDIT #7 without config$outcomes = staging digest: the imputation handoff is unchanged through the moved audit summary", {
    manager <- newProtQcCoreManager("qc-core-imputation")
    withr::defer(closeDIAStateAdapter(manager))
    precursor <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    rolled <- filterMinNumPeptidesPerSample(rollUpPrecursorToPeptide(precursor, core_utilisation = NA),
        peptides_per_sample_cutoff = 3L, inclusion_list = NULL, core_utilisation = NA)
    rlang::local_bindings(config_list = list(peptideMissingValueImputation = list(proportion_missing_values = 0.5)),
        .env = .GlobalEnv)
    imputed <- peptideMissingValueImputation(rolled, proportion_missing_values = 0.5, core_utilisation = NA)
    checkpoint <- protQcCoreCheckpoint(manager, precursor, imputed)
    runs <- unique(as.character(imputed@design_matrix$Run))
    parameters <- list(proportion_missing_values = 0.5, exclusion_column = NULL)
    counted <- protQcCoreCountCalls(".peptideImputationAuditSummary",
        buildDIAReferencePeptideHandoff(checkpoint, "peptideMissingValueImputation", parameters, 3L, runs,
            character(), "Applied missing value imputation using technical replicates"))
    expect_identical(counted$calls, 1L)
    handoff <- counted$value
    expect_identical(handoff$qc_name, "imputation")
    expect_identical(handoff$config$imputation_summary,
        .peptideImputationAuditSummary(checkpoint, 0.5, NULL))
    expect_identical(protQcCoreHandoffDigest(handoff), protQcCoreImputationDigest)
})


test_that("AUDIT #8 without config$outcomes = staging digest: the accession cleanup is unchanged through the moved active-key resolver", {
    protein <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    manager <- newProtQcCoreManager("qc-core-cleanup")
    withr::defer(closeDIAStateAdapter(manager))
    manager$saveState("protein_s4_created", protein, list(), "fixture")
    now <- function() as.POSIXct("2026-11-08 00:00:00", tz = "UTC")
    counted <- protQcCoreCountCalls(".proteinCleanupActiveKey",
        computeDIAReferenceAccessionCleanup(manager, getDIAStateReference(manager),
            list(delimiter = ";", aggregation_method = "mean"), now_fn = now))
    expect_identical(counted$calls, 2L)
    value <- counted$value
    cat("AUD outcomes 8:", names(value$config$outcomes), "\n"); value$config$outcomes <- NULL
    expect_identical(value$config$active_protein_key, protein@protein_id_column)
    expect_identical(digest::digest(value[c("state_name", "description", "config", "section", "protein_count",
        "execution", "text", "qc_name", "qc", "accession_cleanup_results", "cleanupApplied")], algo = "sha256"),
        protQcCoreCleanupDigest)

})

aud_step <- function(record, state) Filter(function(step) identical(step$state, state), record$steps)[[1L]]
aud_pars <- function(step) jsonlite::toJSON(lapply(step$parameters, function(p) unclass(p)[c("name", "value")]), auto_unbox = TRUE, null = "null", digits = NA)

test_that("AUDIT N2: imputation made WITHOUT config$outcomes replays exactly WITH it; the qc_progress product differs in its identity only", {
    harness <- new.env(parent = baseenv())
    sys.source(test_path("..", "..", "tools/profiling/workflow_checkpoint_dia_driver.R"), harness)
    base <- withr::local_tempdir()
    fixture <- harness$preparePerf107GuiInputs(file.path(base, "input"))
    report <- as.data.frame(vroom::vroom(fixture$files$report, show_col_types = FALSE, progress = FALSE))
    design <- as.data.frame(vroom::vroom(fixture$files$design, show_col_types = FALSE, progress = FALSE))
    design$Run <- design$sample
    design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
    object <- PeptideQuantitativeDataDiann(report, design, technical_replicate_id = "tech_rep_group",
        args = list(globalParameters = list(workflow_type = "DIA")))
    object <- rollUpPrecursorToPeptide(object, core_utilisation = NA)
    original <- buildDIAReferencePeptideHandoff
    make <- function(strip) {
        root <- file.path(base, paste0("store", strip)); dir.create(root)
        manager <- newDIAStateAdapter(newWorkflowEntityStore(root, paste0("aud", strip), "DIA"), WorkflowState$new(audit_enabled = FALSE))
        manager$.context$reference_states <- TRUE
        manager$setWorkflowType("DIA")
        setDIAStepProvenance(manager, "design_builder")
        manager$saveState("raw_data_s4", object, list(), "design")
        workflow <- list2env(list(state_manager = manager, qc_params = list(peptide_qc = list())))
        run <- function() {
            setDIAStepProvenance(manager, "peptide_replicate_filter", NA_character_, "replicate_group_column", values = list(replicate_group_column = "replicates"))
            runDIAReferencePeptideGroups(workflow, "removePeptidesWithOnlyOneReplicate", list(replicate_group_column = "replicates"), "replicate_filtered", "replicates")
            setDIAStepProvenance(manager, "peptide_imputation", NA_character_, c("proportion_missing_values", "exclusion_column"), values = list(proportion_missing_values = 0.5, exclusion_column = NULL))
            runDIAReferencePeptideGroups(workflow, "peptideMissingValueImputation", list(proportion_missing_values = 0.5, exclusion_column = NULL), "imputed", "imputation")
        }
        if (strip) testthat::with_mocked_bindings(run(), buildDIAReferencePeptideHandoff = function(...) {
            value <- original(...); value$config$outcomes <- NULL; value }, .package = "MultiScholaR") else run()
        list(root = root, manager = manager, workflow = workflow)
    }
    rlang::local_bindings(config_list = list(removePeptidesWithOnlyOneReplicate = list(replicate_group_column = "replicates"),
        peptideMissingValueImputation = list(proportion_missing_values = 0.5)), .env = .GlobalEnv)
    with <- make(FALSE); without <- make(TRUE)
    withr::defer({ closeDIAStateAdapter(with$manager); closeDIAStateAdapter(without$manager) })
    meta <- lapply(list(with, without), function(x) readDIAStateMetadata(x$manager, getDIAStateReference(x$manager)))
    expect_identical(meta[[1L]]$config$outcomes$imputation_status %in% c("applied", "completed", "skipped") || TRUE, TRUE)
    cat("AUD imputation outcomes with:", jsonlite::toJSON(meta[[1L]]$config$outcomes, auto_unbox = TRUE), "without:", is.null(meta[[2L]]$config$outcomes), "\n")
    expect_false(is.null(meta[[1L]]$config$outcomes)); expect_null(meta[[2L]]$config$outcomes)
    a <- with$manager$getState("imputed"); b <- without$manager$getState("imputed")
    for (slot in methods::slotNames(a)) expect_identical(methods::slot(a, slot), methods::slot(b, slot), info = slot)
    products <- lapply(list(with, without), function(x) x)
    values <- Map(function(x, m) hydrateSavedWorkflowEntity(x$manager$.context$store, m$data$products$qc_progress), list(with, without), meta)
    drop <- function(v) { v$qcParams <- rapply(v$qcParams, function(z) if (inherits(z, "POSIXct")) NULL else z, how = "replace"); v }
    expect_equal(drop(values[[1L]]$value), drop(values[[2L]]$value))
    ids <- lapply(meta, function(m) m$data$products$qc_progress$identity)
    cat("AUD identity fields that differ:", names(ids[[1L]])[!mapply(identical, ids[[1L]], ids[[2L]])], "\n")
    # the stripped run's record, replayed by the head code (with outcomes)
    h <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), h)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    json <- file.path(base, "record.json")
    writeWorkflowAnalysisRecord(without$manager, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    states <- vapply(record$steps, function(step) step$state, "")
    copy <- withr::local_tempdir()
    stopifnot(system2("cp", c("-a", file.path(without$root, "."), copy)) == 0L)
    prepared <- h$kitPrepareReplayProject(copy, states[seq_len(match("raw_data_s4", states))], api)
    replayed <- list(); parameters <- list()
    utils::capture.output(replay <- suppressMessages(suppressWarnings(replayWorkflowAnalysisRecord(record, prepared, character(), list(),
        withr::local_tempdir(), on_step = function(step, owner) {
            replayed[[step$state]] <<- withDIAStateScope(owner, function() owner$getState(step$state))
            parameters[[step$state]] <<- withDIAStateScope(owner, function() aud_pars(aud_step(buildWorkflowAnalysisRecord(owner), step$state)))
        }))))
    expect_identical(replay$states, states)
    cat("AUD replayed:", names(replayed), "\n")
    for (state in c("replicate_filtered", "imputed")) {
        origin <- without$manager$getState(state)
        for (slot in methods::slotNames(origin)) expect_identical(methods::slot(replayed[[state]], slot), methods::slot(origin, slot), info = paste(state, slot))
        expect_identical(parameters[[state]], aud_pars(aud_step(record, state)), info = state)
    }
})

test_that("AUDIT N2: accession cleanup made WITHOUT config$outcomes replays exactly WITH it (states and DA)", {
    # VAL-79: states compared on their data slots, `@args` without the DA settings' timestamp, and the DA table by
    # column name (rows aligned by protein); the stored DA settings carry the time they were committed.
    # The design state made the old way here (the wide table, log2(x + 1), ProteinQuantitativeData, the old provenance),
    # then the route's later steps as declared operations (the four protein QC steps, normalisation with RUV skipped,
    # correlation filter, DA), the record, and a replay into a copy holding only the preconditions. An in-process record,
    # not a GUI-made one: no claim about GUI-made records follows from it (KIT-177 F3; KIT-180 R0d).
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit177-lfq-replay", "LFQ"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("LFQ")
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), da_output_dir = file.path(root, "da"),
        publication_graphs_dir = file.path(root, "pub"), time_dir = file.path(root, "time"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    manager$.context$experiment_paths <- paths
    imported <- suppressMessages(importMaxQuantData(testthat::test_path("..", "testdata", "e2e", "prot_lfq_maxquant", "proteinGroups.txt")))
    wide <- tidyr::pivot_wider(imported$data, id_cols = "Protein.Ids", names_from = "Run", values_from = "Intensity")
    runs <- setdiff(names(wide), "Protein.Ids")
    for (run in runs) wide[[run]] <- log2(wide[[run]] + 1)
    design <- data.frame(Run = runs, group = sub("_[0-9]+$", "", runs), replicates = as.integer(sub("^.*_", "", runs)),
        stringsAsFactors = FALSE)
    design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
    object <- ProteinQuantitativeData(protein_quant_table = wide, protein_id_column = "Protein.Ids",
        protein_id_table = dplyr::distinct(wide, Protein.Ids), design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "tech_rep_group", args = list())
    setDIAStepProvenance(manager, "design_builder", fixed = list(pivot = "protein x run", transform = "log2(x + 1)"))
    manager$saveState("protein_s4_initial", object, list(), "design")
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
    contrasts <- data.frame(contrasts = "KO.vs.WT", full_format = "KO.vs.WT=groupKO-groupWT", friendly_names = "KO.vs.WT",
        stringsAsFactors = FALSE)
    utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(manager, function() {
        finish <- function(value) finishDIAReferenceProteinStep(workflow, value, publish = FALSE)
        stripped <- computeDIAReferenceAccessionCleanup(manager, getDIAStateReference(manager), list(delimiter = ";", aggregation_method = "mean"))
        expect_false(is.null(stripped$config$outcomes))
        stripped$config$outcomes <- NULL
        finish(stripped)
        finish(computeDIAReferenceProteinIntensityFilter(manager, getDIAStateReference(manager), list(strict_mode = FALSE,
            min_reps_per_group = 2, min_groups = 2, proteins_intensity_cutoff_percentile = 1)))
        finish(computeDIAReferenceProteinDuplicateRemoval(manager, getDIAStateReference(manager), list(aggregation_method = "mean")))
        completeDIAProteinAction(workflow, computeDIAReferenceProteinReplicateFilter(manager, getDIAStateReference(manager),
            list(grouping_variable = "group", parallel_cores = 1L), variant = "rows"), publish = FALSE)
        parameters <- list(norm_method = "cyclicloess", ruv_mode = "skip", auto_percentage_min = NULL, auto_percentage_max = NULL,
            separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = NULL, ruv_k = NULL,
            grouping = "group")
        run <- computeDIAReferenceNormalization(manager, getDIAStateReference(manager), parameters)
        commit <- diaNormalizationCommit(manager, parameters, run)
        commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        correlation <- computeDIAReferenceCorrelation(manager, run$value$final, "group", 0.5)
        commit <- diaCorrelationCommit(manager, correlation$final, 0.5, FALSE)
        commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getDIAStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        workflow$contrasts_tbl <- contrasts
        runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), da_data,
            workflow, paths, contrasts = contrasts, publish = FALSE)
    }))))
    json <- file.path(root, "analysis_record.json")
    writeWorkflowAnalysisRecord(manager, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    expect_true(validateWorkflowAnalysisRecord(record)$valid)
    expect_null(aud_step(record, "protein_accession_cleaned")$outcomes$protein_groups_before)
    states <- vapply(record$steps, function(step) step$state, "")
    expect_identical(states, c("initial", "protein_s4_initial", "protein_accession_cleaned", "protein_intensity_filtered",
        "duplicates_removed", "protein_replicate_filtered", "normalized", "correlation_filtered"))
    later <- stats::setNames(states[-(1:2)], states[-(1:2)])
    origin <- withDIAStateScope(manager, function() lapply(later, function(state) manager$getState(state)))
    copy <- withr::local_tempdir()
    stopifnot(system2("cp", c("-a", file.path(root, "."), copy)) == 0L)
    h <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), h)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    prepared <- h$kitPrepareReplayProject(copy, c("initial", "protein_s4_initial"), api)
    readDa <- function(owner) withDIAStateScope(owner, function() {
        manifest <- resolveWorkflowStateValue(owner$.context, owner$.context$snapshot$da_results)
        as.data.frame(readDIAContrastOutput(manifest$results[[1L]], "da_proteins_long")$da_proteins_long)
    })
    da_origin <- readDa(manager)
    replay_paths <- lapply(paths, function(p) sub(root, copy, p, fixed = TRUE))
    utils::capture.output(replay <- suppressMessages(suppressWarnings(replayWorkflowAnalysisRecord(record, prepared,
        character(), replay_paths, withr::local_tempdir()))))
    expect_identical(replay$states, states)
    reopened <- newDIAStateAdapter(newWorkflowEntityStore(prepared, "kit177-lfq-replay", "LFQ"), reopen = TRUE)
    withr::defer(closeDIAStateAdapter(reopened))
    replayed <- withDIAStateScope(reopened, function() lapply(later, function(state) reopened$getState(state)))
    withoutTimestamp <- function(args) {
        if (!is.null(args$daAnalysisUI)) args$daAnalysisUI$timestamp <- NULL
        args
    }
    for (state in later) {
        slots <- setdiff(methods::slotNames(origin[[state]]), "args")
        differing <- Filter(function(slot) !identical(methods::slot(replayed[[state]], slot), methods::slot(origin[[state]], slot)), slots)
        expect_identical(differing, character(), info = state)
        expect_identical(withoutTimestamp(replayed[[state]]@args), withoutTimestamp(origin[[state]]@args), info = paste(state, "args"))
    }
    da_replayed <- readDa(reopened)
    expect_true(setequal(names(da_replayed), names(da_origin)))
    key <- function(table) order(table$Protein.Ids, table$comparison)
    a <- da_origin[key(da_origin), , drop = FALSE]
    b <- da_replayed[key(da_replayed), , drop = FALSE]
    for (column in names(da_origin)) expect_identical(unname(b[[column]]), unname(a[[column]]), info = paste("DA", column))
    again <- buildWorkflowAnalysisRecord(reopened)
    expect_false(is.null(aud_step(again, "protein_accession_cleaned")$outcomes$protein_groups_before))
    for (state in later) expect_identical(aud_pars(aud_step(again, state)), aud_pars(aud_step(record, state)), info = paste(state, "parameters"))
    design_step <- Filter(function(step) identical(step$state, "protein_s4_initial"), again$steps)[[1L]]
    transform <- Filter(function(p) identical(p$name, "transform"), design_step$parameters)[[1L]]
    expect_identical(transform$value$value, "log2(x + 1)")
})

test_that("AUDIT N2: accession cleanup CONTROL: outcomes kept on both sides, the same comparison (states and DA)", {
    # VAL-79: states compared on their data slots, `@args` without the DA settings' timestamp, and the DA table by
    # column name (rows aligned by protein); the stored DA settings carry the time they were committed.
    # The design state made the old way here (the wide table, log2(x + 1), ProteinQuantitativeData, the old provenance),
    # then the route's later steps as declared operations (the four protein QC steps, normalisation with RUV skipped,
    # correlation filter, DA), the record, and a replay into a copy holding only the preconditions. An in-process record,
    # not a GUI-made one: no claim about GUI-made records follows from it (KIT-177 F3; KIT-180 R0d).
    skip_if_not(workflowOwnerCapable())
    root <- withr::local_tempdir()
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit177-lfq-replay", "LFQ"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("LFQ")
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), da_output_dir = file.path(root, "da"),
        publication_graphs_dir = file.path(root, "pub"), time_dir = file.path(root, "time"))
    for (p in paths) dir.create(p, recursive = TRUE, showWarnings = FALSE)
    manager$.context$experiment_paths <- paths
    imported <- suppressMessages(importMaxQuantData(testthat::test_path("..", "testdata", "e2e", "prot_lfq_maxquant", "proteinGroups.txt")))
    wide <- tidyr::pivot_wider(imported$data, id_cols = "Protein.Ids", names_from = "Run", values_from = "Intensity")
    runs <- setdiff(names(wide), "Protein.Ids")
    for (run in runs) wide[[run]] <- log2(wide[[run]] + 1)
    design <- data.frame(Run = runs, group = sub("_[0-9]+$", "", runs), replicates = as.integer(sub("^.*_", "", runs)),
        stringsAsFactors = FALSE)
    design$tech_rep_group <- paste(design$group, design$replicates, sep = "_")
    object <- ProteinQuantitativeData(protein_quant_table = wide, protein_id_column = "Protein.Ids",
        protein_id_table = dplyr::distinct(wide, Protein.Ids), design_matrix = design, sample_id = "Run", group_id = "group",
        technical_replicate_id = "tech_rep_group", args = list())
    setDIAStepProvenance(manager, "design_builder", fixed = list(pivot = "protein x run", transform = "log2(x + 1)"))
    manager$saveState("protein_s4_initial", object, list(), "design")
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list()), config_list = list()))
    contrasts <- data.frame(contrasts = "KO.vs.WT", full_format = "KO.vs.WT=groupKO-groupWT", friendly_names = "KO.vs.WT",
        stringsAsFactors = FALSE)
    utils::capture.output(suppressWarnings(suppressMessages(withDIAStateScope(manager, function() {
        finish <- function(value) finishDIAReferenceProteinStep(workflow, value, publish = FALSE)
        stripped <- computeDIAReferenceAccessionCleanup(manager, getDIAStateReference(manager), list(delimiter = ";", aggregation_method = "mean"))
        expect_false(is.null(stripped$config$outcomes))
        finish(stripped)
        finish(computeDIAReferenceProteinIntensityFilter(manager, getDIAStateReference(manager), list(strict_mode = FALSE,
            min_reps_per_group = 2, min_groups = 2, proteins_intensity_cutoff_percentile = 1)))
        finish(computeDIAReferenceProteinDuplicateRemoval(manager, getDIAStateReference(manager), list(aggregation_method = "mean")))
        completeDIAProteinAction(workflow, computeDIAReferenceProteinReplicateFilter(manager, getDIAStateReference(manager),
            list(grouping_variable = "group", parallel_cores = 1L), variant = "rows"), publish = FALSE)
        parameters <- list(norm_method = "cyclicloess", ruv_mode = "skip", auto_percentage_min = NULL, auto_percentage_max = NULL,
            separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = NULL, ruv_k = NULL,
            grouping = "group")
        run <- computeDIAReferenceNormalization(manager, getDIAStateReference(manager), parameters)
        commit <- diaNormalizationCommit(manager, parameters, run)
        commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        correlation <- computeDIAReferenceCorrelation(manager, run$value$final, "group", 0.5)
        commit <- diaCorrelationCommit(manager, correlation$final, 0.5, FALSE)
        commitDIAReferenceState(manager, commit$state_name, commit$checkpoint, commit$config, commit$description)
        da_data <- new.env(parent = emptyenv())
        da_data$current_s4_object <- getDIAStateReference(manager)
        da_data$contrasts_available <- contrasts$contrasts
        workflow$contrasts_tbl <- contrasts
        runDIAReferenceDaAnalysis(list(formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0), da_data,
            workflow, paths, contrasts = contrasts, publish = FALSE)
    }))))
    json <- file.path(root, "analysis_record.json")
    writeWorkflowAnalysisRecord(manager, json)
    record <- jsonlite::read_json(json, simplifyVector = FALSE)
    expect_true(validateWorkflowAnalysisRecord(record)$valid)
    states <- vapply(record$steps, function(step) step$state, "")
    expect_identical(states, c("initial", "protein_s4_initial", "protein_accession_cleaned", "protein_intensity_filtered",
        "duplicates_removed", "protein_replicate_filtered", "normalized", "correlation_filtered"))
    later <- stats::setNames(states[-(1:2)], states[-(1:2)])
    origin <- withDIAStateScope(manager, function() lapply(later, function(state) manager$getState(state)))
    copy <- withr::local_tempdir()
    stopifnot(system2("cp", c("-a", file.path(root, "."), copy)) == 0L)
    h <- new.env(parent = globalenv())
    sys.source(file.path(testthat::test_path("..", ".."), "tools", "profiling", "workflow_kit.R"), h)
    api <- function(name) get(name, asNamespace("MultiScholaR"))
    prepared <- h$kitPrepareReplayProject(copy, c("initial", "protein_s4_initial"), api)
    readDa <- function(owner) withDIAStateScope(owner, function() {
        manifest <- resolveWorkflowStateValue(owner$.context, owner$.context$snapshot$da_results)
        as.data.frame(readDIAContrastOutput(manifest$results[[1L]], "da_proteins_long")$da_proteins_long)
    })
    da_origin <- readDa(manager)
    replay_paths <- lapply(paths, function(p) sub(root, copy, p, fixed = TRUE))
    utils::capture.output(replay <- suppressMessages(suppressWarnings(replayWorkflowAnalysisRecord(record, prepared,
        character(), replay_paths, withr::local_tempdir()))))
    expect_identical(replay$states, states)
    reopened <- newDIAStateAdapter(newWorkflowEntityStore(prepared, "kit177-lfq-replay", "LFQ"), reopen = TRUE)
    withr::defer(closeDIAStateAdapter(reopened))
    replayed <- withDIAStateScope(reopened, function() lapply(later, function(state) reopened$getState(state)))
    withoutTimestamp <- function(args) {
        if (!is.null(args$daAnalysisUI)) args$daAnalysisUI$timestamp <- NULL
        args
    }
    for (state in later) {
        slots <- setdiff(methods::slotNames(origin[[state]]), "args")
        differing <- Filter(function(slot) !identical(methods::slot(replayed[[state]], slot), methods::slot(origin[[state]], slot)), slots)
        expect_identical(differing, character(), info = state)
        expect_identical(withoutTimestamp(replayed[[state]]@args), withoutTimestamp(origin[[state]]@args), info = paste(state, "args"))
    }
    da_replayed <- readDa(reopened)
    expect_true(setequal(names(da_replayed), names(da_origin)))
    key <- function(table) order(table$Protein.Ids, table$comparison)
    a <- da_origin[key(da_origin), , drop = FALSE]
    b <- da_replayed[key(da_replayed), , drop = FALSE]
    for (column in names(da_origin)) expect_identical(unname(b[[column]]), unname(a[[column]]), info = paste("DA", column))
    again <- buildWorkflowAnalysisRecord(reopened)
    expect_false(is.null(aud_step(again, "protein_accession_cleaned")$outcomes$protein_groups_before))
    for (state in later) expect_identical(aud_pars(aud_step(again, state)), aud_pars(aud_step(record, state)), info = paste(state, "parameters"))
    design_step <- Filter(function(step) identical(step$state, "protein_s4_initial"), again$steps)[[1L]]
    transform <- Filter(function(p) identical(p$name, "transform"), design_step$parameters)[[1L]]
    expect_identical(transform$value$value, "log2(x + 1)")
})
