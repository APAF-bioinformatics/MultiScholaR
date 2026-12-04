# KIT-312 (VAL-547, VAL-553): supplied RUV controls are protected features of the feature-removing intensity and
# expression filters, and are removed at the end of the RUV step. How each test fails on the base: a new argument or
# constructor is absent there, so a test of one fails by an error naming it (T0, T1); the value tests (T4, T5) call the
# new entry first and so also error on the base; the guards (T2, T3) pass on both.

kit312Quiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# 20 features, 8 samples (two groups of four). L01-L03 sit far below the cutoff in every sample; L04 has no value; L05 has
# one value (it fails the per-group count of two); the others are dense and high.
kit312Table <- function() {
    set.seed(312L)
    values <- matrix(stats::rnorm(20L * 8L, 25, 0.5), 20L, 8L, dimnames = list(NULL, paste0("S", 1:8)))
    values[1:3, ] <- 1
    values[4L, ] <- NA_real_
    values[5L, ] <- NA_real_
    values[5L, 1L] <- 30
    data.frame(id = sprintf("L%02d", 1:20), values, stringsAsFactors = FALSE)
}
kit312Groups <- rep(c("A", "B"), each = 4L)

test_that("(KIT-312 T0) every protected variant exists and declares the list's identity; the base declaration does not", {
    for (omic in c("lipidomics", "metabolomics", "transcriptomics")) {
        binding <- omicsDeclarationBindings()[[omic]]
        name <- if (identical(omic, "transcriptomics")) "trx_expression_filter" else paste0(binding$prefix, "_intensity_filter")
        variant <- protectedFilterOperation(name, binding)
        expect_true(all(QC_PROTECTED_IDENTITY_PARAMETERS %in% variant$parameters), info = omic)
        expect_identical(variant$name, name)
        expect_false(any(QC_PROTECTED_IDENTITY_PARAMETERS %in% workflowOperationEntry(name)$declaration$parameters), info = omic)
    }
    parameters <- qcProtectedIdentity(list(protected_features = c("b", "a", "b")))
    expect_identical(parameters$protected_features, c("a", "b"))
    expect_identical(parameters[RUV_SUPPLIED_LIST_PARAMETERS], list(ruv_control_list_sha256 = trxControlListSha256(c("a", "b")),
        ruv_control_count = 2L))
    # a request without a list takes the registry's declaration, parameters as they came
    entry <- workflowOperationEntry("lipid_intensity_filter")
    chosen <- workflowRequestOperation(NULL, entry, NULL, list(a = 1))
    expect_identical(chosen$declaration$parameters, entry$declaration$parameters)
    expect_identical(chosen$parameters, list(a = 1))
})

test_that("(KIT-312 T1) lipid and metabolite filter helpers keep a protected feature and its unprotected twin goes", {
    table <- kit312Table()
    samples <- paste0("S", 1:8)
    protected <- c("L01", "L02", "L04", "L05")
    lipid <- function(protected_ids = NULL) kit312Quiet(lipidIntensityFilteringHelper(table, 15, 0.5, "id", samples, kit312Groups, 2L, 1L,
        protected_ids = protected_ids))
    metab <- function(protected_ids = NULL) kit312Quiet(metaboliteIntensityFilteringHelper(table, 15, 0.5, "id", samples, kit312Groups, 2L, 1L,
        protected_ids = protected_ids))
    for (filter in list(lipid, metab)) {
        plain <- filter()
        expect_identical(plain$id, sprintf("L%02d", 6:20))
        kept <- filter(protected)
        # L01, L02 (low) and L05 (one value) are kept; L03, the unprotected twin of L01, is removed; L04 has no value
        expect_identical(kept$id, sprintf("L%02d", c(1, 2, 5:20)))
        expect_false("L03" %in% kept$id)
        expect_false("L04" %in% kept$id)
    }
})

test_that("(KIT-312 T1, T3) transcriptomics: a low-count control passes the expression mask; a constant or all-zero one is still removed", {
    skip_if_not_installed("edgeR")
    set.seed(3120L)
    group <- factor(rep(c("A", "B"), each = 4L))
    counts <- matrix(stats::rpois(200L * 8L, 200), 200L, 8L, dimnames = list(sprintf("g%03d", 1:200), paste0("s", 1:8)))
    counts[1:3, ] <- matrix(stats::rpois(24L, 0.7), 3L, 8L)
    counts[1:3, 1L] <- 1
    counts[1:3, 2L] <- 2
    counts[4L, ] <- 0
    counts[5L, ] <- 30
    plain <- trxExpressionFilter(counts, group)
    expect_false(any(c("g001", "g002", "g003") %in% rownames(plain$filtered_counts)))
    protected <- trxExpressionFilter(counts, group, protected = c("g001", "g002", "g004", "g005", "absent"))
    expect_true(all(c("g001", "g002") %in% rownames(protected$filtered_counts)))
    expect_false("g003" %in% rownames(protected$filtered_counts))
    expect_false(any(c("g004", "g005") %in% rownames(protected$filtered_counts)))
    # the mask is the counts' own: protected rows are counted beside it
    expect_identical(sum(protected$keep_expr), sum(plain$keep_expr) + 3L)
    # empty = the filter as before
    expect_identical(trxExpressionFilter(counts, group, protected = character()), plain)
})

kit312LipidKept <- function(listed, variant, env = parent.frame()) {
    fixture <- lipidDeclarationsOwner(withr::local_tempdir(.local_envir = env))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    binding <- lipidomicsDeclarationBinding
    step <- omicsIntensityFilterStep(binding, 50, 0.5, protected_features = listed)
    step$parameters$variant <- variant
    kit312Quiet(runWorkflowOmicsReferenceStep(fixture$owner, step, fixture$workflow$config_list))
    object <- readLipidWorkflowState(fixture$owner)
    list(ids = lapply(object@lipid_data, function(table) as.character(table$LipidName)), object = object)
}

test_that("(KIT-312 T1) lipidomics step: whole and partitioned variants keep the protected controls the filter would remove", {
    plain <- kit312LipidKept(NULL, "whole")
    all_ids <- lapply(lipidDeclarationsObject()@lipid_data, function(table) as.character(table$LipidName))
    removed <- setdiff(unique(all_ids$LCMS_Pos), plain$ids$LCMS_Pos)
    removed <- removed[grepl("^pos_L", removed)]
    expect_gte(length(removed), 3L)
    listed <- removed[1:2]
    for (variant in c("whole", "partitioned")) {
        kept <- kit312LipidKept(listed, variant)
        expect_true(all(listed %in% kept$ids$LCMS_Pos), info = variant)
        expect_false(removed[[3L]] %in% kept$ids$LCMS_Pos, info = variant)
        expect_setequal(kept$ids$LCMS_Pos, union(plain$ids$LCMS_Pos, listed))
        expect_identical(kept$ids$LCMS_Neg, plain$ids$LCMS_Neg, info = variant)
        expect_identical(kept$object@args[[QC_PROTECTED_ARGS_KEY]], sort(listed, method = "radix"), info = variant)
        # the record's note: the two listed controls failed the rule and were kept; a run without a list holds none
        expect_identical(kept$object@args[[QC_PROTECTED_KEPT_KEY]]$lipid_intensity_filter$kept, sort(listed, method = "radix"),
            info = variant)
        expect_null(plain$object@args[[QC_PROTECTED_KEPT_KEY]])
    }
})

test_that("(KIT-312 T2) no list, an empty list: the step, its declaration, its parameters and its kept rows are the unprotected ones", {
    binding <- lipidomicsDeclarationBinding
    expect_identical(omicsIntensityFilterStep(binding, 50, 0.5, protected_features = character())$parameters,
        omicsIntensityFilterStep(binding, 50, 0.5)$parameters)
    expect_identical(trxExpressionFilterStep(protected_features = NULL)$parameters, list())
    plain <- kit312LipidKept(NULL, "whole")
    empty <- kit312LipidKept(character(), "whole")
    expect_identical(empty$ids, plain$ids)
    expect_null(empty$object@args[[QC_PROTECTED_ARGS_KEY]])
})

kit312RuvJourney <- function(listed_filter, ruv, env = parent.frame()) {
    withr::local_options(MultiScholaR.ruv_design_panel = TRUE, .local_envir = env)
    fixture <- lipidDeclarationsOwner(withr::local_tempdir(.local_envir = env))
    withr::defer(closeDIAStateAdapter(fixture$owner), envir = env)
    owner <- fixture$owner
    config <- fixture$workflow$config_list
    kit312Quiet({
        runLipidReferenceIntensityFilter(owner, 1, 0.5, config, hydrate = FALSE, protected_features = listed_filter)
        runLipidReferenceDuplicateResolution(owner, config, hydrate = FALSE)
        commitLipidReferenceStoreStep(owner, "lipid_qc_finalize", "lipid_qc_complete", config, "QC processing complete - ready for normalization")
        runLipidReferenceItsdNormalisation(owner, "median", NULL, config, hydrate = FALSE)
        runLipidReferenceLog2(owner, 1, config, hydrate = FALSE)
        runLipidReferenceBetweenSampleNormalisation(owner, "cyclicloess", config, hydrate = FALSE)
    })
    run <- kit312Quiet(runLipidReferenceRuv(owner, ruv, config, hydrate = FALSE))
    list(fixture = fixture, run = run, object = readLipidWorkflowState(owner))
}

kit312RuvParameters <- function(design = "supplied_controls", ids = NULL) {
    list(ruv_design = design, ruv_grouping_variable = "group", ruv_k = 1L, ruv_k_rule = "user", ruv_k_seed = NULL, ruv_control_ids = ids)
}

test_that("(KIT-312 T4, T5) lipidomics RUV with a supplied list: the controls reach the factors, then leave the corrected and the uncorrected tables", {
    listed <- c(sprintf("pos_L%02d", 5:16), sprintf("neg_L%02d", 5:16))
    out <- kit312RuvJourney(listed, kit312RuvParameters(ids = listed))
    value <- out$run$value
    expect_identical(unlist(value$control_count, use.names = FALSE), c(12L, 12L))
    ids <- function(tables) lapply(tables, function(table) as.character(table$LipidName))
    expect_false(any(listed %in% unlist(ids(out$object@lipid_data))))
    expect_false(any(listed %in% unlist(ids(out$object@args$ruv_uncorrected_assays))))
    expect_identical(lapply(value$ruv_controls_removed, length), list(LCMS_Pos = 12L, LCMS_Neg = 12L))
    expect_identical(value$ruv_controls_removed_sha256, trxControlListSha256(unlist(value$ruv_controls_removed, use.names = FALSE)))
    # the features that are not controls stay
    expect_true(all(c("pos_L01", "neg_L01") %in% unlist(ids(out$object@lipid_data))))
})

test_that("(KIT-312 T7) the RUV step refuses a protected list that is not its supplied list, and a record under the earlier rule is not checked", {
    listed <- c(sprintf("pos_L%02d", 5:16), sprintf("neg_L%02d", 5:16))
    refused <- function(filtered, ruv) tryCatch(kit312RuvJourney(filtered, ruv), error = function(e) e)
    # the filters ran without the list, the step has one
    expect_s3_class(refused(NULL, kit312RuvParameters(ids = listed)), "workflow_execution_invalid")
    # the filters kept a list, the step uses another design
    expect_s3_class(refused(listed, kit312RuvParameters("groups_all_features")), "workflow_execution_invalid")
    # a different list
    expect_s3_class(refused(listed, kit312RuvParameters(ids = listed[-1L])), "workflow_execution_invalid")
    # the earlier rule (a 0.9.1 record's replay): no check, the controls stay in the tables
    withr::local_options(MultiScholaR.ruv_supplied_controls = "tested")
    out <- kit312RuvJourney(NULL, kit312RuvParameters(ids = listed))
    expect_true(all(listed %in% unlist(lapply(out$object@lipid_data, function(table) as.character(table$LipidName)))))
    expect_null(out$run$value$ruv_controls_removed)
})

kit312ProtRun <- function(listed, env = parent.frame(), protected = listed) {
    object <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    object@args[[QC_PROTECTED_ARGS_KEY]] <- protected
    manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = env), "kit-312", "DIA"),
        WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager), envir = env)
    manager$.context$reference_states <- TRUE
    manager$saveState("protein_replicate_filtered", object, list(), "source")
    source <- getDIAStateReference(manager)
    parameters <- list(norm_method = "quantile", ruv_mode = "manual", auto_percentage_min = NULL, auto_percentage_max = NULL,
        separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1, grouping = "group",
        ruv_design = "supplied_controls", ruv_k_rule = "user", ruv_k_seed = NULL, ruv_control_ids = listed)
    kit312Quiet(withDIAStateScope(manager, function() {
        run <- computeDIAReferenceNormalization(manager, source, parameters)
        list(value = run$value, final = readDIAExecutionComponents(manager, run$value$final),
            ids = as.character(object@protein_quant_table[[object@protein_id_column]]))
    }))
}

test_that("(KIT-312 T4, T5) classic proteomics RUV with a supplied list: the controls leave the final table and the matrix the DA tests", {
    skip_if_not_installed("sva")
    object <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    ids <- as.character(object@protein_quant_table[[object@protein_id_column]])
    listed <- ids[seq(1L, length(ids), by = 3L)]
    out <- kit312ProtRun(listed)
    final_ids <- as.character(out$final@protein_quant_table[[out$final@protein_id_column]])
    expect_false(any(listed %in% final_ids))
    expect_gt(length(final_ids), 0L)
    expect_false(any(listed %in% rownames(out$final@args$ruv_uncorrected_quant)))
    expect_identical(out$value$ruv_controls_removed, sort(listed, method = "radix"))
    expect_identical(out$value$ruv_controls_removed_sha256, trxControlListSha256(listed))
    expect_gt(out$value$ruv_model$control_count, 0L)
    # the earlier rule (a 0.9.1 record's replay): the controls stay
    withr::local_options(MultiScholaR.ruv_supplied_controls = "tested")
    earlier <- kit312ProtRun(listed)
    expect_true(all(listed %in% as.character(earlier$final@protein_quant_table[[earlier$final@protein_id_column]])))
    expect_null(earlier$value$ruv_controls_removed)
})

test_that("(KIT-312 T7) classic proteomics: the supplied list is the list the filters kept, or the step is refused", {
    skip_if_not_installed("sva")
    object <- makeWorkflowCheckpointProtein(readWorkflowCheckpointRecipe("small"))
    ids <- as.character(object@protein_quant_table[[object@protein_id_column]])
    listed <- ids[seq(1L, length(ids), by = 3L)]
    # a list on the step only
    expect_error(kit312ProtRun(listed, protected = NULL), class = "workflow_execution_invalid")
    # a different list
    expect_error(kit312ProtRun(listed, protected = ids[2:6]), class = "workflow_execution_invalid")
    # a protected list under another design
    manual <- function(protected) {
        manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(.local_envir = parent.frame()), "kit-312-t7", "DIA"),
            WorkflowState$new(audit_enabled = FALSE))
        withr::defer(closeDIAStateAdapter(manager))
        manager$.context$reference_states <- TRUE
        object@args[[QC_PROTECTED_ARGS_KEY]] <- protected
        manager$saveState("protein_replicate_filtered", object, list(), "source")
        parameters <- list(norm_method = "quantile", ruv_mode = "manual", auto_percentage_min = NULL, auto_percentage_max = NULL,
            separation_metric = NULL, k_penalty_weight = NULL, adaptive_k_penalty = NULL, ruv_percentage = 50, ruv_k = 1,
            grouping = "group", ruv_design = "groups_all_features", ruv_k_rule = "user", ruv_k_seed = NULL, ruv_control_ids = NULL)
        kit312Quiet(withDIAStateScope(manager, function() computeDIAReferenceNormalization(manager, getDIAStateReference(manager), parameters)))
    }
    expect_error(manual(listed), class = "workflow_execution_invalid")
    # the earlier rule (a 0.9.1 record): no check
    withr::local_options(MultiScholaR.ruv_supplied_controls = "tested")
    expect_no_error(manual(listed))
})

# ---- Proteomics filters (DIA peptide intensity and replicate, protein missingness and replicate) --------------------------
# How each fails on the base: `protected_ids` and `protected_features` are absent there, so a helper call errors by an unused
# argument and a compute call ignores the list (the control is removed): every test below fails on the base.

test_that("(KIT-312 T0) the protected variants of the four proteomics filters declare the list's identity; the base declarations do not", {
    for (name in c("peptide_intensity_filter", "peptide_replicate_filter", "protein_intensity_filter", "protein_replicate_filter")) {
        variant <- protectedFilterOperation(name, NULL)
        expect_identical(variant$name, name)
        expect_true(all(QC_PROTECTED_IDENTITY_PARAMETERS %in% variant$parameters), info = name)
        expect_false(any(QC_PROTECTED_IDENTITY_PARAMETERS %in% workflowOperationEntry(name)$declaration$parameters), info = name)
        expect_true(name %in% QC_PROTECTED_OPERATIONS)
        # the unprotected variant is the registry's: the same declared names and fixed markers
        expect_identical(variant$fixed, workflowOperationEntry(name)$declaration$fixed, info = name)
    }
    # the four validators let the list through, and refuse a malformed one
    policy <- workflowExecutionPolicy(FALSE)
    requests <- list(
        peptide_intensity_filter = list(strict_mode = FALSE, min_reps_per_group = 1L, min_groups = 1L,
            peptides_intensity_cutoff_percentile = 5),
        peptide_replicate_filter = list(replicate_group_column = "replicates"),
        protein_intensity_filter = list(strict_mode = FALSE, min_reps_per_group = 1L, min_groups = 1L,
            proteins_intensity_cutoff_percentile = 1),
        protein_replicate_filter = list(grouping_variable = "group"))
    for (name in names(requests)) {
        expect_no_error(validateWorkflowActionParameters(name, c(requests[[name]], list(protected_features = c("P1", "P2"))), policy))
        expect_error(validateWorkflowActionParameters(name, c(requests[[name]], list(protected_features = 1:2)), policy),
            class = "workflow_execution_invalid")
        expect_error(validateWorkflowActionParameters(name, c(requests[[name]], list(protected_features = c("P1", NA))), policy),
            class = "workflow_execution_invalid")
    }
})

# Four runs, two groups of two (replicates = the group). P1 is dense; P2 sits in one run of each group's second member; P3 is low
# everywhere; P4 has no value at all.
k312PepDesign <- data.frame(Run = paste0("R", 1:4), group = c("A", "A", "B", "B"), replicates = c("A", "A", "B", "B"),
    stringsAsFactors = FALSE)
k312PepTable <- function() {
    long <- function(protein, peptide, runs, values) data.frame(Protein.Group = protein, Stripped.Sequence = peptide, Run = runs,
        Peptide.Normalised = values, stringsAsFactors = FALSE)
    rbind(long("P1", "AAK", paste0("R", 1:4), c(20, 21, 22, 23)),
        long("P2", "BBK", c("R2", "R4"), c(20, 21)),
        long("P3", "CCK", paste0("R", 1:4), c(1, 1, 1, 1)),
        long("P4", "DDK", paste0("R", 1:4), rep(NA_real_, 4L)))
}

test_that("(KIT-312 T1) the DIA peptide intensity filter keeps the peptides of a protected protein that has a value; the twin and the empty one go", {
    run <- function(protected_ids = NULL) peptideIntensityFilteringHelper(k312PepTable(), k312PepDesign,
        min_peptide_intensity_threshold = 10, sample_id_column = "Run", grouping_variable = "group",
        protein_id_column = "Protein.Group", peptide_sequence_column = "Stripped.Sequence",
        peptide_quantity_column = "Peptide.Normalised", core_utilisation = NA, min_reps_per_group = 2, min_groups = 2,
        strict_mode = FALSE, return_filter_result = TRUE, protected_ids = protected_ids)
    # P2 has one run per group, P3 is below the threshold, P4 has no value: only P1 passes
    expect_identical(unique(run()$data$Protein.Group), "P1")
    kept <- run(c("P2", "P3", "P4"))
    expect_identical(unique(kept$data$Protein.Group), c("P1", "P2", "P3"))
    expect_identical(nrow(kept$data), 4L + 2L + 4L)
    # the ledger and the summary say the same
    expect_identical(kept$removal_ledger$Protein.Group, "P4")
    expect_identical(kept$summary$retained_feature_count, 3L)
    # an absent id is no error
    expect_identical(unique(run("NOT_THERE")$data$Protein.Group), "P1")
})

test_that("(KIT-312 T1) the DIA peptide replicate filter retains the peptides of a protected protein", {
    peptides <- k312PepTable()
    names(peptides)[names(peptides) == "Protein.Group"] <- "Protein.Ids"
    run <- function(protected_ids = NULL) removePeptidesWithOnlyOneReplicateHelper(peptides, k312PepDesign, Run, Run, replicates,
        Protein.Ids, Stripped.Sequence, core_utilisation = NA, return_filter_result = TRUE, protected_ids = protected_ids)
    # P2 is in one run of each group: supported by no group
    expect_false("P2" %in% run()$data$Protein.Ids)
    kept <- run("P2")
    expect_true("P2" %in% kept$data$Protein.Ids)
    expect_identical(nrow(kept$data), nrow(run()$data) + 2L)
    expect_identical(kept$summary$removed_feature_count, run()$summary$removed_feature_count - 1L)
    expect_identical(nrow(kept$removal_ledger), nrow(run()$removal_ledger) - 1L)
})

# The table without the kept-by-exemption note the filters attach for a run with a list.
k312NoKept <- function(x) {
    attr(x, "kept_by_exemption") <- NULL
    x
}

# Six samples, two groups of three (replicates = the group); P_ctrl has a value in one run of each group, P_twin the same,
# P_none has no value; the others are dense.
k312ProtDesign <- data.frame(Run = paste0("R", 1:6), group = rep(c("A", "B"), each = 3L), replicates = rep(c("A", "B"), each = 3L),
    stringsAsFactors = FALSE)
k312ProtTable <- function() {
    ids <- c(sprintf("P%03d", 1:20), "P_ctrl", "P_twin", "P_none")
    values <- 20 + outer(seq_along(ids), 1:6, function(i, j) i / 10 + ((7 * i + 3 * j) %% 10) / 100)
    dimnames(values) <- list(ids, k312ProtDesign$Run)
    values[c("P_ctrl", "P_twin"), ] <- NA_real_
    values[c("P_ctrl", "P_twin"), c("R1", "R4")] <- 25
    values["P_none", ] <- NA_real_
    data.frame(Protein.Ids = ids, values, row.names = NULL, check.names = FALSE, stringsAsFactors = FALSE)
}

test_that("(KIT-312 T1) the protein missingness filter keeps a protected protein that has a value; the twin and the empty one go", {
    run <- function(protected_ids = NULL) kit312Quiet(removeRowsWithMissingValuesPercentHelper(k312ProtTable(), cols = "Protein.Ids",
        design_matrix = k312ProtDesign, sample_id = Run, row_id = Protein.Ids, grouping_variable = group,
        groupwise_percentage_cutoff = 0, max_groups_percentage_cutoff = 0, proteins_intensity_cutoff_percentile = 0,
        protected_ids = protected_ids))
    expect_setequal(run()$Protein.Ids, sprintf("P%03d", 1:20))
    kept <- run(c("P_ctrl", "P_none"))
    expect_setequal(kept$Protein.Ids, c(sprintf("P%03d", 1:20), "P_ctrl"))
    expect_false("P_twin" %in% kept$Protein.Ids)
    expect_false("P_none" %in% kept$Protein.Ids)
    # a protein that passes anyway is unchanged, and an absent id is no error
    expect_identical(k312NoKept(run("P001")), run())
    expect_identical(k312NoKept(run("NOT_THERE")), run())
})

test_that("(KIT-312 T1) the protein replicate filter keeps a protected protein that has a value; the twin and the empty one go", {
    long <- tidyr::pivot_longer(k312ProtTable(), cols = !dplyr::all_of("Protein.Ids"), names_to = "Run", values_to = "log_values")
    run <- function(protected_ids = NULL) removeProteinsWithOnlyOneReplicateHelper(input_table = long, samples_id_tbl = k312ProtDesign,
        input_table_sample_id_column = Run, sample_id_tbl_sample_id_column = Run, replicate_group_column = group,
        protein_id_column = Protein.Ids, quantity_column = log_values, core_utilisation = NA, protected_ids = protected_ids)
    expect_setequal(run()$Protein.Ids, sprintf("P%03d", 1:20))
    kept <- run(c("P_ctrl", "P_none"))
    expect_setequal(kept$Protein.Ids, c(sprintf("P%03d", 1:20), "P_ctrl"))
    expect_identical(nrow(kept), 21L * 6L)
    expect_identical(k312NoKept(run("P001")), run())
})

test_that("(KIT-312 T1) the protein filters on a saved state, whole and by pages: the protected control passes both and the state carries the list", {
    root <- withr::local_tempdir()
    manager <- newDIAStateAdapter(newWorkflowEntityStore(root, "kit-312-prot", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$setWorkflowType("DIA")
    paths <- list(source_dir = file.path(root, "src"), protein_qc_dir = file.path(root, "pqc"), da_output_dir = file.path(root, "da"),
        publication_graphs_dir = file.path(root, "pub"), time_dir = file.path(root, "time"), results_dir = file.path(root, "res"))
    for (path in paths) dir.create(path, recursive = TRUE, showWarnings = FALSE)
    manager$.context$experiment_paths <- paths
    table <- k312ProtTable()
    object <- ProteinQuantitativeData(protein_quant_table = table, design_matrix = k312ProtDesign, sample_id = "Run", group_id = "group",
        technical_replicate_id = "replicates", protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = table$Protein.Ids, stringsAsFactors = FALSE),
        args = list(globalParameters = list(workflow_type = "LFQ")))
    manager$saveState("protein_accession_cleaned", object, list(), "fixture")
    source <- getDIAStateReference(manager)
    listed <- c("P_ctrl", "P_none")
    intensity <- list(strict_mode = TRUE, min_reps_per_group = 1L, min_groups = 1L, proteins_intensity_cutoff_percentile = 1)
    # without the list: nothing recorded, no entry in the arguments, the control is removed
    plain <- kit312Quiet(withDIAStateScope(manager, function() computeDIAReferenceProteinIntensityFilter(manager, source, intensity)))
    expect_null(plain$checkpoint$slots$args[[QC_PROTECTED_ARGS_KEY]])
    expect_null(manager$.context$pending_provenance)
    expect_false("P_ctrl" %in% as.character(materializeDIATable(manager$.context, plain$reference)$Protein.Ids))
    # with it
    kept <- kit312Quiet(withDIAStateScope(manager, function() computeDIAReferenceProteinIntensityFilter(manager, source,
        c(intensity, list(protected_features = rev(listed))))))
    kept_ids <- as.character(materializeDIATable(manager$.context, kept$reference)$Protein.Ids)
    expect_true("P_ctrl" %in% kept_ids)
    expect_false(any(c("P_twin", "P_none") %in% kept_ids))
    expect_identical(kept$config$strict_mode, TRUE)
    expect_false("protected_features" %in% names(kept$config))
    expect_identical(unlist(kept$checkpoint$slots$args[[QC_PROTECTED_ARGS_KEY]], use.names = FALSE), sort(listed, method = "radix"))
    # the controls the rule would have removed and that were kept: P_ctrl (P_none has no value); it lacks values in four runs
    expect_identical(kept$checkpoint$slots$args[[QC_PROTECTED_KEPT_KEY]]$protein_intensity_filter$kept, "P_ctrl")
    expect_identical(length(kept$checkpoint$slots$args[[QC_PROTECTED_KEPT_KEY]]$protein_intensity_filter$complete), 0L)
    expect_null(plain$checkpoint$slots$args[[QC_PROTECTED_KEPT_KEY]])
    # the step's provenance names the list and its identity, whole
    pending <- manager$.context$pending_provenance
    expect_identical(pending$operation, "protein_intensity_filter")
    expect_true(all(c("protected_features", RUV_SUPPLIED_LIST_PARAMETERS) %in% pending$parameter_names))
    expect_identical(pending$values$protected_features, sort(listed, method = "radix"))
    expect_identical(pending$values$ruv_control_count, 2L)
    expect_identical(pending$values$ruv_control_list_sha256, trxControlListSha256(listed))
    # the replicate filter on the filtered state, both variants
    workflow <- list2env(list(state_manager = manager, qc_params = list(protein_qc = list())))
    kit312Quiet(withDIAStateScope(manager, function() finishDIAReferenceProteinStep(workflow, kept, publish = FALSE)))
    filtered <- getDIAStateReference(manager)
    for (variant in c("whole", "rows")) {
        replicate <- kit312Quiet(withDIAStateScope(manager, function() computeDIAReferenceProteinReplicateFilter(manager, filtered,
            list(grouping_variable = "group", protected_features = listed), variant = variant)))
        replicate_ids <- as.character(materializeDIATable(manager$.context, replicate$reference)$Protein.Ids)
        expect_true("P_ctrl" %in% replicate_ids, info = variant)
        expect_false(any(c("P_twin", "P_none") %in% replicate_ids), info = variant)
        expect_identical(unlist(replicate$checkpoint$slots$args[[QC_PROTECTED_ARGS_KEY]], use.names = FALSE),
            sort(listed, method = "radix"), info = variant)
        expect_identical(replicate$checkpoint$slots$args[[QC_PROTECTED_KEPT_KEY]]$protein_replicate_filter$kept, "P_ctrl", info = variant)
        # the earlier filter's entry stays beside it
        expect_identical(replicate$checkpoint$slots$args[[QC_PROTECTED_KEPT_KEY]]$protein_intensity_filter$kept, "P_ctrl", info = variant)
    }
    # the list on a state the consistency rule reads: the state's own list passes, another is refused
    expect_no_error(assertRuvProtectedListMatches(kept$checkpoint$slots$args[[QC_PROTECTED_ARGS_KEY]], listed))
    expect_error(assertRuvProtectedListMatches(kept$checkpoint$slots$args[[QC_PROTECTED_ARGS_KEY]], "P001"),
        class = "workflow_execution_invalid")
})

test_that("(KIT-312 T1) the DIA peptide filters on a saved state, partitioned and grouped: the protected protein keeps its peptides", {
    precursor <- makeWorkflowCheckpointPeptide(readWorkflowCheckpointRecipe("small"))
    rolled <- filterMinNumPeptidesPerSample(rollUpPrecursorToPeptide(precursor, core_utilisation = NA),
        peptides_per_sample_cutoff = 3L, inclusion_list = NULL, core_utilisation = NA)
    rlang::local_bindings(config_list = list(peptideIntensityFiltering = list(),
        removePeptidesWithOnlyOneReplicate = list(replicate_group_column = "replicates")), .env = .GlobalEnv)
    protein <- rolled@protein_id_column
    peptide <- rolled@peptide_sequence_column
    quantity <- rolled@norm_quantity_column
    data <- rolled@peptide_data
    proteins <- unique(as.character(data[[protein]]))
    expect_gte(length(proteins), 3L)
    control <- proteins[[1L]]
    twin <- proteins[[2L]]
    # the control and its twin are seen in one run only per peptide, and high: both fail every rule
    single <- as.character(data[[protein]]) %in% c(control, twin) & duplicated(data[c(protein, peptide)])
    data <- data[!single, , drop = FALSE]
    data[[quantity]][as.character(data[[protein]]) %in% c(control, twin)] <- max(data[[quantity]], na.rm = TRUE)
    rolled@peptide_data <- data
    manager <- newDIAStateAdapter(newWorkflowEntityStore(withr::local_tempdir(), "kit-312-pep", "DIA"), WorkflowState$new(audit_enabled = FALSE))
    withr::defer(closeDIAStateAdapter(manager))
    manager$.context$reference_states <- TRUE
    manager$saveState("input", rolled, list(), "fixture")
    reference <- getDIAStateReference(manager)
    sections <- list(
        peptideIntensityFiltering = list(strict_mode = TRUE, min_reps_per_group = 1L, min_groups = 1L,
            peptides_intensity_cutoff_percentile = 5, grouping_variable = "group"),
        removePeptidesWithOnlyOneReplicate = list(replicate_group_column = "replicates"))
    keys <- function(value) {
        table <- materializeDIATable(manager$.context, value$reference)
        paste(as.character(table[[protein]]), as.character(table[[peptide]]), sep = "|")
    }
    for (section in names(sections)) for (variant in c("partitioned", "grouped")) {
        info <- paste(section, variant)
        plain <- kit312Quiet(computeDIAReferencePeptideGroups(manager, reference, section, sections[[section]], variant = variant))
        kept <- kit312Quiet(computeDIAReferencePeptideGroups(manager, reference, section,
            c(sections[[section]], list(protected_features = control)), variant = variant))
        control_keys <- unique(paste(control, as.character(data[[peptide]][as.character(data[[protein]]) == control]), sep = "|"))
        twin_keys <- unique(paste(twin, as.character(data[[peptide]][as.character(data[[protein]]) == twin]), sep = "|"))
        expect_false(any(control_keys %in% keys(plain)), info = info)
        expect_true(all(control_keys %in% keys(kept)), info = info)
        # the peptide level names the control, and cannot tell a complete one
        entry <- kept$checkpoint$slots$args[[QC_PROTECTED_KEPT_KEY]][[diaPeptideGroupOperations[[section]]]]
        expect_identical(entry$kept, control, info = info)
        expect_null(entry$complete, info = info)
        expect_null(plain$checkpoint$slots$args[[QC_PROTECTED_KEPT_KEY]], info = info)
        expect_false(any(twin_keys %in% keys(kept)), info = info)
        # every other peptide is decided as without the list
        other <- function(value) setdiff(keys(value), control_keys)
        expect_identical(other(kept), other(plain), info = info)
        expect_null(plain$checkpoint$slots$args[[QC_PROTECTED_ARGS_KEY]], info = info)
        expect_identical(unlist(kept$checkpoint$slots$args[[QC_PROTECTED_ARGS_KEY]], use.names = FALSE), control, info = info)
        expect_false("protected_features" %in% names(kept$config), info = info)
        expect_identical(manager$.context$pending_provenance$values$protected_features, control, info = info)
    }
})

# ---- The record's fields: the controls a filter kept although they failed its rule (item 3) -------------------------------------
# How each fails on the base: the note, its helpers and the record fields are absent there.

test_that("(KIT-312 R1) the helpers: entries sort and combine; the record fields count them and say where completeness is unknown", {
    entry <- qcKeptByExemption(c("b", "a", "a"), c("a"))
    expect_identical(entry, list(kept = c("a", "b"), complete = "a"))
    expect_identical(qcKeptByExemptionOutcomes(entry), list(protected_kept = 2L, protected_kept_sha256 = trxControlListSha256(c("a", "b")),
        kept_complete = 1L, kept_incomplete = 1L))
    unknown <- qcKeptByExemptionOutcomes(qcKeptByExemption("a"))
    expect_identical(unknown$protected_kept, 1L)
    expect_true(is.na(unknown$kept_complete) && is.na(unknown$kept_incomplete))
    expect_identical(qcKeptByExemptionOutcomes(qcKeptByExemption(character(), character()))$protected_kept_sha256, NA_character_)
    expect_null(qcCombineKeptByExemption(list(NULL, NULL)))
    combined <- qcCombineKeptByExemption(list(qcKeptByExemption("a", "a"), NULL, qcKeptByExemption(c("a", "c"), character())))
    expect_identical(combined, list(kept = c("a", "c"), complete = "a"))
    expect_null(qcCombineKeptByExemption(list(qcKeptByExemption("a", "a"), qcKeptByExemption("b")))$complete)
    args <- qcSetKeptByExemptionArgs(qcSetKeptByExemptionArgs(list(), "x", entry), "y", qcKeptByExemption("z"))
    expect_identical(qcKeptByExemptionIds(args), c("a", "b", "z"))
    expect_identical(qcSetKeptByExemptionArgs(list(k = 1), "x", NULL), list(k = 1))
    expect_null(qcKeptByExemptionIds(list()))
})

test_that("(KIT-312 R2) lipid and metabolite helpers: the note names the controls the rule would have removed, and which have every value", {
    table <- kit312Table()
    samples <- paste0("S", 1:8)
    lipid <- function(protected_ids = NULL) kit312Quiet(lipidIntensityFilteringHelper(table, 15, 0.5, "id", samples, kit312Groups, 2L, 1L,
        protected_ids = protected_ids))
    metab <- function(protected_ids = NULL) kit312Quiet(metaboliteIntensityFilteringHelper(table, 15, 0.5, "id", samples, kit312Groups, 2L, 1L,
        protected_ids = protected_ids))
    for (filter in list(lipid, metab)) {
        # L01, L02: low in every sample (complete); L05: one value (incomplete); L04: no value (not kept); L10: passes anyway
        note <- attr(filter(c("L01", "L02", "L04", "L05", "L10")), "kept_by_exemption")
        expect_identical(note, list(kept = c("L01", "L02", "L05"), complete = c("L01", "L02")))
        expect_null(attr(filter(), "kept_by_exemption"))
    }
})

test_that("(KIT-312 R2) transcriptomics: the expression mask names the controls it would have removed, for a run with a list only", {
    skip_if_not_installed("edgeR")
    set.seed(3120L)
    group <- factor(rep(c("A", "B"), each = 4L))
    counts <- matrix(stats::rpois(200L * 8L, 200), 200L, 8L, dimnames = list(sprintf("g%03d", 1:200), paste0("s", 1:8)))
    counts[1:3, ] <- matrix(stats::rpois(24L, 0.7), 3L, 8L)
    counts[1:3, 1L] <- 1
    counts[1:3, 2L] <- 2
    expect_null(trxExpressionFilter(counts, group)$rescued_expr)
    rescued <- trxExpressionFilter(counts, group, protected = c("g001", "g002", "g150"))$rescued_expr
    expect_identical(rownames(counts)[rescued], c("g001", "g002"))
})

test_that("(KIT-312 R2) protein helpers: the note names the controls kept although they failed, and none of those without a value", {
    table <- k312ProtTable()
    missing <- function(protected_ids) kit312Quiet(removeRowsWithMissingValuesPercentHelper(table, cols = "Protein.Ids",
        design_matrix = k312ProtDesign, sample_id = Run, row_id = Protein.Ids, grouping_variable = group,
        groupwise_percentage_cutoff = 0, max_groups_percentage_cutoff = 0, proteins_intensity_cutoff_percentile = 0,
        protected_ids = protected_ids))
    expect_identical(attr(missing(c("P_ctrl", "P_none", "P001")), "kept_by_exemption"),
        list(kept = "P_ctrl", complete = character()))
    expect_null(attr(missing(NULL), "kept_by_exemption"))
    long <- tidyr::pivot_longer(table, cols = !dplyr::all_of("Protein.Ids"), names_to = "Run", values_to = "log_values")
    replicate <- function(protected_ids) removeProteinsWithOnlyOneReplicateHelper(input_table = long, samples_id_tbl = k312ProtDesign,
        input_table_sample_id_column = Run, sample_id_tbl_sample_id_column = Run, replicate_group_column = group,
        protein_id_column = Protein.Ids, quantity_column = log_values, core_utilisation = NA, protected_ids = protected_ids)
    expect_identical(attr(replicate(c("P_ctrl", "P_none", "P001")), "kept_by_exemption"),
        list(kept = "P_ctrl", complete = character()))
    expect_null(attr(replicate(NULL), "kept_by_exemption"))
})

test_that("(KIT-312 R3) the record of a filter step carries the note's fields; a step without a list carries none", {
    entry <- qcKeptByExemption(c("a", "b"), "a")
    record <- list(config = NULL, data = list(slots = list(args = list(qc_protected_kept = list(lipid_intensity_filter = entry)))))
    outcomes <- workflowRecordStepOutcomes(list(), "lipid_intensity_filtered", "lipid_intensity_filter", record, list(rows = 5L, columns = 3L))
    expect_identical(outcomes[c("protected_kept", "protected_kept_sha256", "kept_complete", "kept_incomplete")],
        qcKeptByExemptionOutcomes(entry))
    bare <- list(config = NULL, data = list(slots = list(args = list())))
    expect_identical(names(workflowRecordStepOutcomes(list(), "lipid_intensity_filtered", "lipid_intensity_filter", bare,
        list(rows = 5L, columns = 3L))), c("rows", "columns"))
})

test_that("(KIT-312 R4) the RUV summary names the controls the filters kept, in a row and in the methods sentence, only when there are some", {
    outcomes <- list(ruv_design = "supplied_controls", ruv_replicate_structure = "group", ruv_grouping_variable = "group",
        ruv_k_rule = "user", ruv_k = 2L, ruv_control_rule = "supplied_list", ruv_control_list_count = 5L, ruv_control_list_found = 5L,
        ruv_control_list_sha256 = "abc", ruv_control_count = 4L, ruv_applied = TRUE, ruv_da_method = "limma_factors_in_model",
        ruv_method = "RUVIII")
    summary_of <- function(o) workflowRuvDesignSummary(list(omic_type = "proteomics",
        steps = list(list(operation = "normalization-ruv", outcomes = o))))
    with <- summary_of(c(outcomes, list(ruv_control_count_kept_by_exemption = 3L)))
    expect_true("Supplied controls kept through the quality filters" %in% with$rows$field)
    expect_match(with$methods, "3 supplied controls were kept through the quality filters", fixed = TRUE)
    without <- summary_of(outcomes)
    expect_false("Supplied controls kept through the quality filters" %in% without$rows$field)
    expect_false(grepl("kept through the quality filters", without$methods, fixed = TRUE))
})
