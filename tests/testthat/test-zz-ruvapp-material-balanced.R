# Probe (not for merging): RUV factors estimated with and without the pooled samples, on synthetic data.
library(testthat)

probeQuiet <- function(expr) {
    value <- NULL
    utils::capture.output(value <- suppressWarnings(suppressMessages(expr)))
    value
}

# 2000 proteins, A1-6, B1-6, P1-3 pooled (group "Pool"); proteins 1:100 are 1.5 higher in B. `batch`: the samples of a
# second batch, which shifts 40% of the proteins (protein-specific, sd 1). `pool`: "set" = the set of the earlier
# numbers (pooled samples are one more group, 1.0 lower, same noise); "material" = the pooled sample is the average of
# A and B with technical noise only (ordinary samples then carry biological noise 0.35 and technical noise 0.2).
ruvSet <- function(seed, batch = character(), pool = "set") {
    set.seed(seed)
    runs <- c(paste0("A", 1:6), paste0("B", 1:6), paste0("P", 1:3))
    n <- 2000L
    ids <- paste0("p", seq_len(n))
    base <- stats::rnorm(n, 22, 3)
    truth <- c(rep(1.5, 100L), rep(0, n - 100L))
    values <- matrix(base, n, 15L, dimnames = list(ids, runs))
    values[, 7:12] <- values[, 7:12] + truth
    if (pool == "set") {
        values <- values + stats::rnorm(n * 15L, 0, 0.4)
        values[, 13:15] <- values[, 13:15] - 1.0
    } else {
        values[, 13:15] <- values[, 13:15] + truth / 2
        values[, 1:12] <- values[, 1:12] + stats::rnorm(n * 12L, 0, 0.35)
        values <- values + stats::rnorm(n * 15L, 0, 0.2)
    }
    if (length(batch)) {
        shift <- ifelse(stats::runif(n) < 0.4, stats::rnorm(n, 0, 1), 0)
        values[, batch] <- values[, batch] + shift
    }
    missing <- matrix(stats::runif(n * 15L), n, 15L) < stats::plogis(6 - 0.3 * values)
    values[missing] <- NA
    values <- values[rowSums(!is.na(values[, 1:6])) >= 3 & rowSums(!is.na(values[, 7:12])) >= 3, ]
    imputed <- probeQuiet(limpa::dpcImpute(values, dpc = limpa::dpc(values))$E)
    list(values = imputed, truth = truth[match(rownames(imputed), ids)], batch = batch)
}

POOL <- "material"
BATCH <- c("A4", "A5", "A6", "B4", "B5", "B6", "P3")
LABEL <- "material-balanced"

shippedObject <- function(values, marked, batch) {
    runs <- colnames(values)
    design <- data.frame(Run = runs, group = c(A = "A", B = "B", P = "Pool")[substr(runs, 1L, 1L)], replicates = runs,
        stringsAsFactors = FALSE)
    if (marked) design$sample_role <- ifelse(substr(runs, 1L, 1L) == "P", "pooled", "sample")
    if (length(batch)) design$batch <- ifelse(runs %in% batch, "b2", "b1")
    table <- data.frame(Protein.Ids = rownames(values), values, check.names = FALSE, stringsAsFactors = FALSE, row.names = NULL)
    methods::new("ProteinQuantitativeData", protein_quant_table = table, protein_id_column = "Protein.Ids",
        protein_id_table = data.frame(Protein.Ids = rownames(values), stringsAsFactors = FALSE), design_matrix = design,
        sample_id = "Run", group_id = "group", technical_replicate_id = "replicates",
        args = list(globalParameters = list(workflow_type = "LFQ")))
}

# The app's DA of a protein object, default settings; a call is a BH adjusted p below 0.05.
shippedDa <- function(object, truth) {
    result <- probeQuiet(differentialAbundanceAnalysis(object,
        contrasts_tbl = data.frame(contrasts = "B_vs_A=groupB-groupA", stringsAsFactors = FALSE), formula_string = "~ 0 + group",
        da_q_val_thresh = 0.05, treat_lfc_cutoff = 0, eBayes_trend = TRUE, eBayes_robust = TRUE, args_row_id = "Protein.Ids",
        qvalue_column = "fdr_value_bh_adjustment", raw_pvalue_column = "raw_pvalue"))
    table <- result$contrasts_results$results[[1L]]
    stopifnot("fdr_value_bh_adjustment" %in% names(table), all(rownames(table) %in% names(truth)))
    called <- !is.na(table$fdr_value_bh_adjustment) & table$fdr_value_bh_adjustment < 0.05
    changed <- truth[rownames(table)] != 0
    c(sum(called), sum(called & changed), sum(called & !changed), nrow(table))
}

# The app's check of the factors against the groups, with the arguments the classic RUV step gives it. `ordinary`: the same
# check on the ordinary samples' rows only, which the app does NOT do; kept beside it for information.
shippedCheck <- function(object, factors, k_estimate) {
    design <- object@design_matrix
    groups <- ruvFactorGroups(factors$W, design, "Run", "group")
    one <- function(W, groups) {
        check <- probeQuiet(ruvGroupAssociationCheck(W, groups, "proteomics", "groups_all_features", factors$ruv_k_rule,
            factors$k, k_estimate))
        c(outcome = check$ruv_group_association_outcome, fired = as.integer(ruvAssociationIsAssociated(
            check$ruv_group_association_outcome, check$ruv_group_association, check$ruv_group_association_reference)),
            value = signif(check$ruv_group_association, 4))
    }
    if (is.null(factors$W)) return(c("no_factors", 0, NA, "no_factors", 0, NA))
    keep <- rownames(factors$W) %in% design$Run[omicsDesignSampleRoles(design) == "sample"]
    c(one(factors$W, groups), one(factors$W[keep, , drop = FALSE], groups[keep]))
}

test_that("probe: the shipped check, the shipped default RUV design and the declared batch", {
    skip_if_not_installed("limpa")
    skip_if_not_installed("sva")
    seeds <- eval(parse(text = Sys.getenv("RUV_SEEDS", "2001:2100")))
    message("PROBE3 info | ", LABEL, " | replay options: ", paste(names(options())[startsWith(names(options()), "MultiScholaR")], collapse = " "))
    for (seed in seeds) {
        set <- ruvSet(seed, batch = BATCH, pool = POOL)
        values <- set$values
        truth <- stats::setNames(set$truth, rownames(values))
        emit <- function(kind, ...) message(paste(c(kind, LABEL, seed, ...), collapse = ","))
        marked <- shippedObject(values, TRUE, character())
        emit("DA", "none", 0L, shippedDa(declareProtRuvNoFactors(marked, list(ruv_design = "none", reason = "probe")), truth))
        for (arm in c("in", "out")) {
            object <- shippedObject(values, arm == "out", character())
            # The design as the app runs it: k estimated (num_sv_be), its default seed.
            default <- tryCatch(probeQuiet(computeProtRuvModelFactors(object, ruv_k_rule = "num_sv_be",
                ruv_grouping_variable = "group")), error = function(e) e)
            if (inherits(default, "condition")) {
                emit("REFUSED", arm, "default", gsub("[,\n]", " ", conditionMessage(default)))
            } else {
                emit("WARN", arm, "default", default$k, default$k, shippedCheck(object, default, default$ruv_k_estimate))
                if (arm == "out") {
                    state <- if (default$k > 0L) {
                        corrected <- probeQuiet(ruvIII_C_Varying(protRuvGroupReplicateObject(object),
                            ruv_grouping_variable = "group", ruv_number_k = default$k, ctrl = default$controls))
                        attachProtRuvModelFactors(corrected, object, default)
                    } else declareProtRuvNoFactors(object, list(ruv_design = "groups_all_features",
                        ruv_k_rule = "num_sv_be", ruv_k_estimate = 0L, reason = "k estimated as 0"))
                    emit("DA", "default", default$k, shippedDa(state, truth))
                }
            }
            # A typed k of 2 or 3: the app records the estimated number beside it (from every sample of the object, as the
            # RUV step does) and checks against a limit only where the two are equal.
            beside <- probeQuiet(recordRuvFactorCountBesideUserK(as.matrix(object@protein_quant_table[, object@design_matrix$Run]),
                object@design_matrix$group, RUV_FACTOR_COUNT_SEED))
            for (k in 2:3) {
                factors <- tryCatch(probeQuiet(computeProtRuvModelFactors(object, ruv_k = k, ruv_k_rule = "user",
                    ruv_grouping_variable = "group")), error = function(e) e)
                if (inherits(factors, "condition")) {
                    emit("REFUSED", arm, k, gsub("[,\n]", " ", conditionMessage(factors)))
                } else emit("WARN", arm, paste0("k", k), k, beside$k_estimate, shippedCheck(object, factors, beside$k_estimate))
            }
        }
        if (length(BATCH) && endsWith(LABEL, "partly")) {
            declared <- declareProtRuvNoFactors(shippedObject(values, TRUE, BATCH), list(ruv_design = "batch_in_model",
                ruv_batch_column = "batch", reason = "probe"))
            emit("DA", "batch", 0L, shippedDa(declared, truth))
        }
    }
    expect_true(TRUE)
})
