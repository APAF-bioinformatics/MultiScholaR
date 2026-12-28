# KIT-314 Part B, classic proteomics: the two batch designs (`batch_in_model`, `groups_all_features_batch`). The batch is the
# design's `batch` column, carried in the differential expression model as a fixed term beside the groups, never as a W column; the factors of the
# combined design are limited by the rank of [groups, batch]. Today's designs are untouched.

kit314ClassicFixture <- function(seed = 20261204L, proteins = 200L, per_group = 6L) {
    set.seed(seed)
    groups <- rep(c("control", "treated"), each = per_group)
    n_samples <- length(groups)
    x <- matrix(stats::rnorm(proteins, 22, 2), proteins, n_samples) +
        outer(c(rep(1, 20), rep(0, proteins - 20)), as.numeric(groups == "treated")) +
        matrix(stats::rnorm(proteins * n_samples, 0, 0.4), proteins, n_samples)
    dimnames(x) <- list(sprintf("PG_%05d", seq_len(proteins)), sprintf("run_%03d", seq_len(n_samples)))
    design <- data.frame(Run = colnames(x), group = groups, replicates = seq_len(n_samples),
        tech_rep_group = paste0("u", seq_len(n_samples)), batch = rep(c("b1", "b2"), length.out = n_samples),
        stringsAsFactors = FALSE)
    list(x = x, design = design)
}

kit314ClassicObject <- function(fixture, design = fixture$design) {
    quant <- as.data.frame(c(list(Protein.Group = rownames(fixture$x)), as.data.frame(fixture$x)), check.names = FALSE,
        stringsAsFactors = FALSE)
    methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(fixture$x), stringsAsFactors = FALSE), design_matrix = design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group",
        args = list(globalParameters = list(workflow_type = "LFQ")))
}

test_that("T6 the limit with a batch in the model is n - rank([groups, batch]) - 1, and the option without a batch is unchanged", {
    fixture <- kit314ClassicFixture()
    declaration <- omicBatchDeclaration(fixture$design, "group")
    expect_identical(declaration$residual_df, 9L)
    plain <- ruvFactorCountLimit(12L, 2L, 2L, 100L)
    expect_identical(plain$k_max, 9L)
    batched <- ruvFactorCountLimit(12L, 2L, 2L, 100L, batch_residual_df = declaration$residual_df)
    expect_identical(batched$k_max, 8L)
    expect_identical(batched$binding, "a residual degree of freedom beside the groups and the batch")
})

test_that("T6 the combined design computes its factors with the batch declared, limits k by it, and refuses an undeclared or aliased batch", {
    fixture <- kit314ClassicFixture()
    normalised <- kit314ClassicObject(fixture)
    factors <- suppressMessages(computeProtRuvModelFactors(normalised, ruv_k = 1L, ruv_k_rule = "user",
        ruv_grouping_variable = "group", ruv_batch_column = "batch"))
    expect_identical(factors$ruv_batch_column, "batch")
    expect_identical(protRuvModelDesign(factors), "groups_all_features_batch")
    expect_identical(factors$k, 1L)
    # a k above n - rank([groups, batch]) - 1 is refused, never reduced
    expect_error(suppressMessages(computeProtRuvModelFactors(normalised, ruv_k = 9L, ruv_k_rule = "user",
        ruv_grouping_variable = "group", ruv_batch_column = "batch")), class = "ruv_k_above_limit")
    undeclared <- kit314ClassicObject(fixture, fixture$design[, setdiff(names(fixture$design), "batch")])
    expect_error(computeProtRuvModelFactors(undeclared, ruv_k = 1L, ruv_k_rule = "user", ruv_grouping_variable = "group",
        ruv_batch_column = "batch"), class = "prot_ruv_batch_not_estimable")
    aliased <- fixture$design
    aliased$batch <- aliased$group
    expect_error(computeProtRuvModelFactors(kit314ClassicObject(fixture, aliased), ruv_k = 1L, ruv_k_rule = "user",
        ruv_grouping_variable = "group", ruv_batch_column = "batch"), class = "prot_ruv_batch_not_estimable")
    # today's option: no batch field on the value
    expect_null(suppressMessages(computeProtRuvModelFactors(normalised, ruv_k = 1L, ruv_k_rule = "user",
        ruv_grouping_variable = "group"))$ruv_batch_column)
})

test_that("T6 the combined design's state carries the batch term beside W, once, and its DA method is its own", {
    fixture <- kit314ClassicFixture()
    normalised <- kit314ClassicObject(fixture)
    factors <- suppressMessages(computeProtRuvModelFactors(normalised, ruv_k = 1L, ruv_k_rule = "user",
        ruv_grouping_variable = "group", ruv_batch_column = "batch"))
    corrected <- suppressMessages(ruvIII_C_Varying(protRuvGroupReplicateObject(normalised), ruv_grouping_variable = "group",
        ruv_number_k = factors$k, ctrl = factors$controls))
    state <- attachProtRuvModelFactors(corrected, normalised, factors)
    expect_identical(state@args$ruvCovariates$ruv_batch_column, "batch")
    expect_identical(state@args$ruvCovariates$ruv_design, "groups_all_features_batch")
    resolved <- resolveProtRuvModelInput(state, "~ 0 + group")
    expect_identical(resolved$formula_used, "~ 0 + group + W1 + batch")
    expect_identical(resolved$w_terms, "W1")
    expect_identical(workflowRuvDaMethodOfArgs(state@args), "ruv_factors_batch_exact_se_trend_robust")
    expect_identical(resolveProtRuvModelInput(state, "~ 0 + group + batch")$formula_used, "~ 0 + group + batch + W1")
    expect_error(resolveProtRuvModelInput(state, "~ 0 + group + factor(batch)"), class = "prot_ruv_batch_not_estimable")
})

test_that("T6 the batch alone in the model tests the normalised table with the batch term, no W, and refuses an aliased batch", {
    fixture <- kit314ClassicFixture()
    declared <- declareProtRuvNoFactors(kit314ClassicObject(fixture), list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))
    expect_identical(declared@args$ruvCovariates$ruv_batch_column, "batch")
    resolved <- resolveProtRuvModelInput(declared, "~ 0 + group")
    expect_identical(resolved$formula_used, "~ 0 + group + batch")
    expect_null(resolved$matrix)
    expect_identical(resolved$w_terms, character())
    # KIT-320: the state declares the exact step; under the earlier rule it declares nothing and keeps the earlier code
    expect_identical(declared@args$ruvCovariates$ruv_batch_se, "exact_per_comparison")
    expect_identical(workflowRuvDaMethodOfArgs(declared@args), "ruv_batch_exact_se_trend_robust")
    earlier <- withr::with_options(list(MultiScholaR.ruv_batch_se = "contrasts_fit"),
        declareProtRuvNoFactors(kit314ClassicObject(fixture), list(ruv_design = "batch_in_model", ruv_batch_column = "batch")))
    expect_false("ruv_batch_se" %in% names(earlier@args$ruvCovariates))
    expect_identical(workflowRuvDaMethodOfArgs(earlier@args), "ruv_batch_trend_robust")
    expect_false(any(grepl("^W[0-9]+$", names(declared@design_matrix))))
    aliased <- fixture$design
    aliased$batch <- aliased$group
    object <- declareProtRuvNoFactors(kit314ClassicObject(fixture, aliased), list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))
    expect_error(resolveProtRuvModelInput(object, "~ 0 + group"), class = "prot_ruv_batch_not_estimable")
    # an earlier design without factors declares no batch and keeps its formula
    none <- declareProtRuvNoFactors(kit314ClassicObject(fixture), list(ruv_design = "none"))
    expect_null(none@args$ruvCovariates$ruv_batch_column)
    expect_identical(resolveProtRuvModelInput(none, "~ 0 + group")$formula_used, "~ 0 + group")
    expect_identical(workflowRuvDaMethodOfArgs(none@args), "ruv_none_trend_robust")
})

test_that("T6 the batch alone in the model runs the DA with the batch term", {
    fixture <- kit314ClassicFixture()
    declared <- declareProtRuvNoFactors(kit314ClassicObject(fixture), list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))
    result <- NULL
    utils::capture.output(result <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(declared,
        contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
        formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))))
    expect_false(is.null(result))
})

test_that("T6 the request selects the variant that declares ruv_batch_column for the two batch designs only", {
    entry <- workflowOperationEntry("normalization-ruv")
    base <- list(norm_method = "cyclicloess", ruv_mode = "skip", grouping = "group", ruv_k_rule = "user", ruv_k_seed = 1L)
    chosen <- function(design) workflowRequestOperation(NULL, entry, NULL, c(base, list(ruv_design = design)))$declaration$parameters
    expect_true("ruv_batch_column" %in% chosen("batch_in_model"))
    expect_true("ruv_batch_column" %in% chosen("groups_all_features_batch"))
    expect_false("ruv_batch_column" %in% chosen("groups_all_features"))
    expect_false("ruv_batch_column" %in% chosen("none"))
    expect_false("ruv_batch_column" %in% diaNormalizationOperation()$parameters)
})

test_that("T6 the record fields: NA for an existing option, a 0.9.1 record reads with the new field NA", {
    expect_true("ruv_batch_column" %in% RUV_DESIGN_RECORD_FIELDS)
    expect_identical(RUV_DESIGN_RECORD_FIELDS_091, setdiff(RUV_DESIGN_RECORD_FIELDS, c("ruv_batch_column", "ruv_batch_levels")))
    existing <- ruvDesignRecordFields(ruv_design = "groups_all_features", ruv_k = 2L)
    expect_identical(names(existing), RUV_DESIGN_RECORD_FIELDS)
    expect_true(is.na(existing$ruv_batch_column))
    expect_identical(ruvDesignRecordFields(ruv_design = "batch_in_model", ruv_batch_column = "batch")$ruv_batch_column, "batch")
    old <- as.list(ruvDesignRecordFields(ruv_design = "groups_all_features")[RUV_DESIGN_RECORD_FIELDS_091])
    read <- ruvDesignRecordOutcomes(old)
    expect_identical(names(read), RUV_DESIGN_RECORD_FIELDS)
    expect_true(is.na(read$ruv_batch_column))
    expect_identical(read$ruv_design, "groups_all_features")
    expect_null(ruvDesignRecordOutcomes(list(k = 2L)))
    expect_identical(ruvDesignDaMethods("ruv_batch_trend_robust")[["test"]], "limma_treat_trend_robust")
    expect_identical(ruvDesignDaMethods("ruv_factors_batch_exact_se_trend_robust")[["se"]], "exact_per_comparison")
    expect_true("ruv_batch_column" %in% RUV_DESIGN_REQUEST_PARAMETERS)
})

test_that("T6 a feature whose observed samples lose estimability under the batch is not tested and is counted with its reason", {
    fixture <- kit314ClassicFixture()
    # PG_00001 is observed only in the samples of one batch within each group's pair of runs: control b1 and treated b2 only,
    # so the batch and the group contrast cannot be separated for it, where ~ group alone still estimates it
    lost_samples <- fixture$design$Run[!(fixture$design$group == "control" & fixture$design$batch == "b1") &
        !(fixture$design$group == "treated" & fixture$design$batch == "b2")]
    fixture$x["PG_00001", lost_samples] <- NA_real_
    declared <- declareProtRuvNoFactors(kit314ClassicObject(fixture), list(ruv_design = "batch_in_model", ruv_batch_column = "batch"))
    contrast <- "treated_vs_control=grouptreated-groupcontrol"
    formula <- "~ 0 + group + batch"
    design_m <- stats::model.matrix(stats::as.formula(formula), declared@design_matrix)
    lost <- ruvBatchInestimableFeatures(fixture$x, design_m, limma::makeContrasts(contrasts = contrast, levels = colnames(design_m)),
        colnames(design_m)[attr(design_m, "assign") == 2L])
    expect_identical(lost, "PG_00001")
    result <- NULL
    utils::capture.output(result <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(declared,
        contrasts_tbl = data.frame(contrasts = contrast, stringsAsFactors = FALSE), formula_string = "~ 0 + group",
        da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))))
    expect_identical(result$da_model$batch_not_estimable$not_tested, "PG_00001")
    expect_identical(result$da_model$batch_not_estimable$reason, "batch not estimable for this feature")
    row <- result$contrasts_results_table[result$contrasts_results_table$Protein.Group == "PG_00001", ]
    expect_true(is.na(row$raw_pvalue))
    # a fully observed feature is tested
    expect_false(is.na(result$contrasts_results_table$raw_pvalue[result$contrasts_results_table$Protein.Group == "PG_00002"]))
    expect_identical(ruvBatchInestimableFeatures(kit314ClassicFixture()$x, design_m,
        limma::makeContrasts(contrasts = contrast, levels = colnames(design_m)), colnames(design_m)[attr(design_m, "assign") == 2L]),
        character())
})

test_that("N-10 classic: a design without a batch writes the names of the record 0.9.1 wrote, the batch name only with a batch", {
    fixture <- kit314ClassicFixture()
    normalised <- kit314ClassicObject(fixture)
    earlier_names <- c("W", "k", "ruv_k_rule", "ruv_k_estimate", "k_max", "k_estimate", "status", "reason", "controls", "ruv_controls",
        "control_count", "protein_count", "replicate_structure", "ruv_grouping_variable")
    for (design in c("groups_all_features", "first_pass_nulls")) {
        plain <- suppressWarnings(suppressMessages(computeProtRuvModelFactors(normalised, ruv_k = 1L, ruv_k_rule = "user",
            ruv_grouping_variable = "group", ruv_design = design)))
        expect_identical(names(plain), earlier_names, info = design)
    }
    batched <- suppressMessages(computeProtRuvModelFactors(normalised, ruv_k = 1L, ruv_k_rule = "user",
        ruv_grouping_variable = "group", ruv_batch_column = "batch"))
    expect_identical(names(batched), c(earlier_names, "ruv_batch_column"))
})
