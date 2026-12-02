# KIT-303 R1-01 (re-check 1): the legacy switch through the DIA store. The DIA normalisation operation runs the sweep and the RUV-III-C
# correction through the workflow store (`utils_workflow_dia_products.R:490/501`); the corrected state is read back from the store and tested.
# Asserted: the stored record's k equals the sweep's best_k, the DA adjusts by it (the item-26 log line, p-values equal to the unadjusted
# test called with that k), and the default (factors in the model, declared route) is not adjusted. On staging there is no record, so the
# first assertion fails there.

kit303sQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

kit303sFixture <- function(seed = 303301L, proteins = 400L, per_group = 6L, missing = 0.02) {
    set.seed(seed)
    groups <- rep(c("control", "treated"), each = per_group)
    n <- length(groups)
    mu <- stats::rnorm(proteins, 22, 2)
    effect <- numeric(proteins)
    effect[sample.int(proteins, 80L)] <- 1
    w <- stats::residuals(stats::lm(stats::rnorm(n) ~ factor(groups)))
    w <- w / stats::sd(w)
    x <- matrix(mu, proteins, n) + outer(effect, as.numeric(groups == "treated")) + outer(stats::rnorm(proteins, 0, 1.2), w) +
        matrix(stats::rnorm(proteins * n, sd = 0.4), proteins, n)
    x[stats::runif(length(x)) < missing] <- NA_real_
    dimnames(x) <- list(sprintf("PG_%05d", seq_len(proteins)), sprintf("run_%03d", seq_len(n)))
    design <- data.frame(Run = colnames(x), group = groups, replicates = seq_len(n), tech_rep_group = paste0("u", seq_len(n)),
        stringsAsFactors = FALSE)
    list(x = x, design = design)
}

kit303sFiltered <- function(fixture) {
    x <- fixture$x
    quant <- as.data.frame(c(list(Protein.Group = rownames(x)), as.data.frame(x)), check.names = FALSE, stringsAsFactors = FALSE)
    object <- methods::new("ProteinQuantitativeData", protein_quant_table = quant, protein_id_column = "Protein.Group",
        protein_id_table = data.frame(Protein.Group = rownames(x), stringsAsFactors = FALSE), design_matrix = fixture$design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "tech_rep_group",
        args = list(globalParameters = list(workflow_type = "LFQ"), ruvIII_C_Varying = list(ruv_number_k = 5L, ruv_grouping_variable = "group")))
    env <- new.env()
    env$config_list <- list()
    object <- kit303sQuiet(updateMissingValueParameters(object, min_reps_per_group = 2, min_groups = 2, env = env))
    kit303sQuiet(removeRowsWithMissingValuesPercent(theObject = object))
}

kit303sStore <- function() {
    saved <- new.env()
    list(saved = saved, checkpoint = function(value, label, from = NULL) {
        assign(label, value, envir = saved)
        label
    }, product = function(value, kind, label) {
        assign(label, value, envir = saved)
        label
    })
}

KIT303S_LEGACY <- list(norm_method = "none", ruv_mode = "automatic", auto_percentage_min = 1, auto_percentage_max = 20,
    separation_metric = "max_difference", k_penalty_weight = 0.5, adaptive_k_penalty = TRUE, ruv_percentage = NA, ruv_k = NA,
    grouping = "group")
KIT303S_DECLARED <- c(KIT303S_LEGACY, list(ruv_design = "groups_all_features", ruv_k_rule = "num_sv_be"))

kit303sDa <- function(object) {
    messages <- character()
    result <- NULL
    withCallingHandlers(
        utils::capture.output(result <- suppressWarnings(differentialAbundanceAnalysis(object,
            contrasts_tbl = data.frame(contrasts = "treated_vs_control=grouptreated-groupcontrol", stringsAsFactors = FALSE),
            formula_string = "~ 0 + group", da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
            args_row_id = "Protein.Group", qvalue_column = "fdr_qvalue", raw_pvalue_column = "raw_pvalue"))),
        message = function(m) {
            messages <<- c(messages, conditionMessage(m))
            invokeRestart("muffleMessage")
        })
    table <- result$contrasts_results$results[[1L]]
    list(messages = messages, p = stats::setNames(table$raw_pvalue, rownames(table)))
}

test_that("KIT-303 R1-01: the legacy switch through the DIA store records the sweep's k, the DA adjusts by it; the default does not", {
    filtered <- kit303sFiltered(kit303sFixture())
    store <- kit303sStore()
    value <- kit303sQuiet(diaNormalizationOperation("legacy")$kernel(filtered, KIT303S_LEGACY, store))
    state <- get(value$final, envir = store$saved)
    best_k <- as.integer(value$best_k)
    expect_gte(best_k, 1L)
    expect_identical(ruvRecordedK(state@args), best_k)                       # stored k = best_k
    expect_identical(state@args$ruv_correction_applied$grouping, "group")
    da <- kit303sDa(state)
    expect_true(any(grepl(sprintf("allows for the %d unwanted factor", best_k), da$messages)))   # the item-26 line; k_apply = best_k
    table <- state@protein_quant_table
    x <- as.matrix(table[, state@design_matrix$Run, drop = FALSE])
    rownames(x) <- table$Protein.Group
    dm <- state@design_matrix
    rownames(dm) <- dm$Run
    direct <- kit303sQuiet(runTestsContrasts(x, contrast_strings = "grouptreated-groupcontrol", design_matrix = dm,
        formula_string = "~ 0 + group", weights = NA, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE,
        group_id = "group", technical_replicate_id = "tech_rep_group", ruv_removed_k = best_k))$results[[1L]]
    expect_equal(unname(da$p[rownames(direct)]), direct$raw_pvalue, tolerance = 1e-10)
    # the default route (factors in the model): the state carries no applied-correction record that adjusts, and the DA logs no adjustment
    store2 <- kit303sStore()
    value2 <- kit303sQuiet(diaNormalizationOperation("declared")$kernel(filtered, KIT303S_DECLARED, store2))
    state2 <- get(value2$final, envir = store2$saved)
    da2 <- kit303sDa(state2)
    expect_false(any(grepl("allows for the", da2$messages)))
})
