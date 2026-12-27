# KIT-314 Part B, DIA with limpa: the two batch designs on the declared-rules carrier (`protein_ruv_covariates`). The batch is
# the design's `batch` column, carried in the dpcDE model as a fixed term, never as a W column; the factors of the combined design
# are limited by rank([groups, batch]); a feature whose observed samples lose estimability under the batch is not tested.

kit314LimpaFixture <- function(seed = 20261205L, proteins = 120L, per_group = 6L) {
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
    rownames(design) <- design$Run
    list(x = x, design = design)
}

kit314LimpaObject <- function(fixture, design = fixture$design, args = list()) {
    x <- fixture$x
    quant <- as.data.frame(c(list(Protein.Group = rownames(x)), as.data.frame(x)), check.names = FALSE, stringsAsFactors = FALSE)
    methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(x), stringsAsFactors = FALSE), design_matrix = design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group", args = args)
}

kit314LimpaParameters <- function(k_rule = "user", k = 1L, design = "groups_all_features_batch") {
    list(ruv_control_rule = "all_features", ruv_k_rule = k_rule, ruv_k = k, ruv_k_seed = 1L, ruv_mode = "covariates",
        ruv_grouping_variable = "group", ruv_design = design, ruv_batch_column = "batch")
}

test_that("T6 limpa: the carrier variant declares ruv_design and ruv_batch_column for the two batch designs only", {
    entry <- workflowOperationEntry("protein_ruv_covariates")
    chosen <- function(design) workflowRequestOperation(NULL, entry, NULL, list(ruv_mode = "covariates", ruv_control_rule = "all_features",
        ruv_k_rule = "user", ruv_k = 1L, ruv_design = design))$declaration$parameters
    expect_true(all(c("ruv_design", "ruv_batch_column") %in% chosen("groups_all_features_batch")))
    expect_true(all(c("ruv_design", "ruv_batch_column") %in% chosen("batch_in_model")))
    expect_false(any(c("ruv_design", "ruv_batch_column") %in% diaRuvCovariatesOperation("declared")$parameters))
    expect_false(any(c("ruv_design", "ruv_batch_column") %in% diaRuvCovariatesOperation()$parameters))
    rules <- protNormDiaRuvDesignRules(list(ruv_design = "groups_all_features_batch", legacy = FALSE, ruv_k_rule = "num_sv_be",
        ruv_batch_column = "batch"))
    expect_identical(rules$ruv_control_rule, "all_features")
    expect_identical(rules$ruv_batch_column, "batch")
    expect_identical(protNormDiaRuvDesignMode(list(ruv_design = "batch_in_model")), "covariates")
})

test_that("T6 limpa: the combined design limits k by rank([groups, batch]) and refuses an undeclared or aliased batch", {
    fixture <- kit314LimpaFixture()
    object <- kit314LimpaObject(fixture)
    result <- suppressMessages(computeDiaRuvCovariatesByRule(object, kit314LimpaParameters()))
    expect_identical(result$status, "ok")
    expect_identical(result$k$k, 1L)
    expect_error(suppressMessages(computeDiaRuvCovariatesByRule(object, kit314LimpaParameters(k = 9L))), class = "ruv_k_above_limit")
    undeclared <- kit314LimpaObject(fixture, fixture$design[, setdiff(names(fixture$design), "batch")])
    expect_error(computeDiaRuvCovariatesByRule(undeclared, kit314LimpaParameters()), class = "prot_ruv_batch_not_estimable")
    aliased <- fixture$design
    aliased$batch <- aliased$group
    expect_error(computeDiaRuvCovariatesByRule(kit314LimpaObject(fixture, aliased), kit314LimpaParameters()),
        class = "prot_ruv_batch_not_estimable")
})

test_that("T6 limpa: the kernel declares the batch beside W (combined) or alone (batch in the model), and each has its DA method", {
    fixture <- kit314LimpaFixture()
    store <- list(checkpoint = function(state, label, from = NULL) state)
    combined <- suppressMessages(diaRuvCovariatesByRuleKernel(kit314LimpaObject(fixture), kit314LimpaParameters(), store))
    expect_identical(combined$final@args$ruvCovariates$ruv_batch_column, "batch")
    expect_identical(combined$final@args$ruvCovariates$k, 1L)
    expect_identical(grep("^W[0-9]+$", names(combined$final@design_matrix), value = TRUE), "W1")
    expect_identical(workflowRuvDaMethodOfArgs(combined$final@args), "dpcde_ruv_factors_batch_exact_se")
    alone <- suppressMessages(diaRuvCovariatesByRuleKernel(kit314LimpaObject(fixture), kit314LimpaParameters(design = "batch_in_model"), store))
    expect_identical(alone$final@args$ruvCovariates$ruv_batch_column, "batch")
    expect_identical(alone$final@args$ruvCovariates$k, 0L)
    expect_identical(alone$best_k, 0L)
    expect_length(grep("^W[0-9]+$", names(alone$final@design_matrix)), 0L)
    # KIT-320: the state declares the exact step; under the earlier rule it declares nothing and keeps the earlier code
    expect_identical(alone$final@args$ruvCovariates$ruv_batch_se, "exact_per_comparison")
    expect_identical(workflowRuvDaMethodOfArgs(alone$final@args), "dpcde_ruv_batch_exact_se")
    earlier <- withr::with_options(list(MultiScholaR.ruv_batch_se = "contrasts_fit"),
        suppressMessages(diaRuvCovariatesByRuleKernel(kit314LimpaObject(fixture), kit314LimpaParameters(design = "batch_in_model"), store)))
    expect_false("ruv_batch_se" %in% names(earlier$final@args$ruvCovariates))
    expect_identical(workflowRuvDaMethodOfArgs(earlier$final@args), "dpcde_ruv_batch")
    expect_identical(alone$parameters$ruv_batch_column, "batch")
    expect_identical(workflowRuvDaMethodOfArgs(list(ruvCovariates = list(k = 0L, ruv_mode = "none", ruv_k_rule = "num_sv_be"))), "dpcde_ruv_none")
})

test_that("T6 limpa: the DA carries the batch term and lists a feature whose observed samples lose estimability, with its reason", {
    skip_if_not_installed("limpa")
    fixture <- kit314LimpaFixture()
    ids <- rownames(fixture$x)
    kept <- fixture$design$Run[(fixture$design$group == "control" & fixture$design$batch == "b1") |
        (fixture$design$group == "treated" & fixture$design$batch == "b2")]
    nobs <- matrix(2L, nrow(fixture$x), ncol(fixture$x), dimnames = dimnames(fixture$x))
    nobs["PG_00001", setdiff(colnames(nobs), kept)] <- 0L
    elist <- methods::new("EList", list(E = fixture$x,
        genes = data.frame(NPrec = rep(2L, length(ids)), PropObs = rep(1, length(ids)), row.names = ids),
        other = list(standard.error = matrix(0.2, nrow(fixture$x), ncol(fixture$x), dimnames = dimnames(fixture$x)), n.observations = nobs)))
    object <- kit314LimpaObject(fixture, args = list(limpa_dpc_quant_results = list(quantified_elist = elist,
        standard_errors = elist$other$standard.error, n_observations = nobs),
        ruvCovariates = list(k = 0L, ruv_mode = "none", ruv_k_rule = NA_character_, ruv_batch_column = "batch")))
    testthat::local_mocked_bindings(dpcDE = function(y, design, plot = TRUE, ...) limma::lmFit(y$E, design), .package = "limpa")
    result <- NULL
    utils::capture.output(result <- suppressWarnings(suppressMessages(differentialAbundanceAnalysis(object,
        contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
        formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))))
    expect_identical(result$da_model$formula_used, "~ 0 + group + batch")
    expect_identical(result$da_model$batch_not_estimable$not_tested, "PG_00001")
    expect_identical(result$da_model$batch_not_estimable$reason, "batch not estimable for this feature")
    table <- result$contrasts_results_table
    expect_true(is.na(table$raw_pvalue[table$Protein.Group == "PG_00001"]))
    expect_false(is.na(table$raw_pvalue[table$Protein.Group == "PG_00002"]))
})

# VAL-1257 (re-audit R5): a batch that holds pooled samples only refuses nothing.
test_that("(VAL-1257 R5) limpa, batch in the model: a batch of pooled samples only is not a refusal", {
    fixture <- kit314LimpaFixture()
    design <- fixture$design
    pooled <- design$Run %in% c("run_006", "run_012")
    design$sample_role <- ifelse(pooled, "pooled", "sample")
    design$group[pooled] <- "Pool"
    design$batch[pooled] <- "b3"
    store <- list(checkpoint = function(state, label, from = NULL) state)
    alone <- NULL
    expect_no_error(alone <- suppressMessages(diaRuvCovariatesByRuleKernel(kit314LimpaObject(fixture, design),
        kit314LimpaParameters(design = "batch_in_model"), store)))
    expect_identical(alone$final@args$ruvCovariates$ruv_batch_column, "batch")
})
