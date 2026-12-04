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
