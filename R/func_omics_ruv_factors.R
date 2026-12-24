# KIT-127: lipidomics and metabolomics RUV with the factors in the model (KIT-124's gate, 2026-11-18). One kernel for
# both omics. Per assay it computes the RUV-III factors W from the features observed in every sample, with the groups
# as replicate sets and either every such feature or a supplied list (internal standards) as controls: arms 7 and 8
# of KIT-124's simulator S4. The differential test then reads the uncorrected values with W in the limma model
# (`runLipidsDA` and `runMetabolitesDA`, `ruv_factors`). The corrected matrix is still produced, for figures, export
# and integration, with each feature's level kept (KIT-123 R2's `restoreRuvFeatureLevels`). Today's design (the
# sweep's controls, `ruvIII_C_Varying`, the test on the corrected matrix) is not routed through this file and is
# unchanged.

#' The designs of the factors-in-the-model path, by the arm of KIT-124's simulator S4 each one is.
#' @noRd
omicsRuvFactorsDesigns <- c(groups_all_features = "arm 7", supplied_controls = "arm 8", first_pass_nulls = "arms 5 and 23")

#' The controls of the design `first_pass_nulls` in one assay (decision M7; KIT-124 simulator S4, arms 5 and 23, its
#' `first_pass` and `daKernel`): the omic's DA kernel without RUV (`~ 0 + group`, eBayes with trend and robust, the
#' declared technical replicates as block) over every pairwise comparison of the groups, on the features whose observed
#' samples estimate every group's coefficient (the others are not tested and are no control); per feature the smallest
#' p-value over the comparisons; the controls are the features with the largest p-values, at most the declared share of
#' those with a p-value (KIT-313; no share: the earlier rule, every feature outside the 25% most significant).
#' @param values Feature-by-sample matrix of the assay (missing values kept).
#' @param assay_design The design rows of the assay's samples, in the order of `values`' columns.
#' @param sample_id,group_id,technical_replicate_id The object's columns.
#' @param fitFn,applyFn The omic's DA halves (`fitLipidDaAssayModel` and `applyLipidDaContrasts`, or the metabolomics
#'   pair).
#' @param share,floor KIT-313: the first-pass variant's share and floor (`ruvFirstPassParameters`); NULL is the earlier rule.
#' @return The control feature ids, in the matrix's row order.
#' @noRd
omicsRuvFirstPassControls <- function(values, assay_design, sample_id, group_id, technical_replicate_id, fitFn, applyFn,
                                      share = NULL, floor = NULL) {
    groups <- sort(unique(as.character(assay_design[[group_id]])))
    if (length(groups) < 2L) abortOmicsRuvFactors("the first pass of the design first_pass_nulls needs two groups or more")
    design <- as.data.frame(assay_design)
    # the groups under syntactic labels in their sorted order (the comparisons are named by them)
    labels <- sprintf("g%0*d", nchar(length(groups)), seq_along(groups))
    design$.first_pass_group <- labels[match(as.character(design[[group_id]]), groups)]
    groups <- labels
    formula <- "~ 0 + .first_pass_group"
    if (anyNA(values)) {
        x <- stats::model.matrix(stats::as.formula(formula), design)
        seen <- is.finite(values)
        pattern <- apply(seen, 1L, function(row) paste(which(row), collapse = ","))
        estimable <- vapply(split(seq_len(nrow(values)), pattern), function(rows) {
            qr(x[seen[rows[[1L]], ], , drop = FALSE])$rank == ncol(x)
        }, logical(1L))
        values <- values[estimable[match(pattern, names(estimable))], , drop = FALSE]
    }
    pairs <- utils::combn(groups, 2L)
    contrasts <- sprintf(".first_pass_group%s-.first_pass_group%s", pairs[2L, ], pairs[1L, ])
    fit <- suppressMessages(fitFn(values, design, formula, sample_id, group_id, technical_replicate_id))
    tables <- suppressMessages(applyFn(fit, contrasts, NA, TRUE, TRUE))$results
    p <- do.call(cbind, lapply(tables, function(table) table[rownames(values), "P.Value"]))
    smallest <- apply(p, 1L, min)
    rownames(values)[ruvFirstPassRankControls(smallest, share, floor)]
}

#' Stop for a wrong argument of the factors-in-the-model kernel.
#' @noRd
abortOmicsRuvFactors <- function(message) {
    rlang::abort(message, class = "omics_ruv_factors_invalid", call = NULL)
}

#' The names of the assay list and feature id slots of a lipidomics or metabolomics object.
#' @noRd
omicsRuvAssaySlots <- function(theObject) {
    if (inherits(theObject, "LipidomicsAssayData")) return(list(data = "lipid_data", id = "lipid_id_column"))
    if (inherits(theObject, "MetaboliteAssayData")) return(list(data = "metabolite_data", id = "metabolite_id_column"))
    abortOmicsRuvFactors("theObject must be a LipidomicsAssayData or MetaboliteAssayData object")
}

#' One assay as a feature-by-sample matrix on the design's samples, in the design's order; non-finite values missing.
#' @noRd
omicsRuvAssayValues <- function(assay, id_column, design_samples, assay_name) {
    samples <- design_samples[design_samples %in% colnames(assay)]
    ids <- as.character(assay[[id_column]])
    if (length(samples) < 2L || !length(ids) || anyNA(ids) || anyDuplicated(ids)) {
        abortOmicsRuvFactors(sprintf("assay '%s' needs unique feature ids and at least two samples of the design", assay_name))
    }
    values <- as.matrix(as.data.frame(lapply(assay[samples], as.numeric), check.names = FALSE))
    values[!is.finite(values)] <- NA_real_
    dimnames(values) <- list(ids, samples)
    values
}

#' The number of factors per assay (`ruv_k`): one whole number of 0 or more for every assay, or one per assay by name. `NA` is a
#' k that could not be estimated; the assay is then refused, not guessed. An infinite k or `NaN` is a wrong argument.
#' @noRd
resolveOmicsRuvFactorsK <- function(ruv_k, assay_names) {
    per_assay <- if (is.list(ruv_k)) ruv_k else stats::setNames(rep(list(ruv_k), length(assay_names)), assay_names)
    if (!all(assay_names %in% names(per_assay))) {
        abortOmicsRuvFactors(sprintf("ruv_k names no value for assay(s): %s", paste(setdiff(assay_names, names(per_assay)), collapse = ", ")))
    }
    lapply(per_assay[assay_names], function(k) {
        if (length(k) == 1L && is.na(k) && !(is.numeric(k) && is.nan(k))) return(NA_integer_)
        if (!is.numeric(k) || length(k) != 1L || !is.finite(k) || k < 0 || k != round(k)) {
            abortOmicsRuvFactors("ruv_k must be a whole number of 0 or more (one for every assay, or one per assay by name)")
        }
        as.integer(k)
    })
}

#' Today's estimate of k, bounded (KIT-127 D4): the automatic sweep's `best_k` per assay, limited to the sample-size
#' limit `calculateAdaptiveMaxK` (in the sweep that limit only weights the score, so a larger k can be returned).
#' @param theObject A `LipidomicsAssayData` or `MetaboliteAssayData` object.
#' @param ruv_results The per-assay list of `runLipidPerAssayRuvOptimization` or `runPerAssayRuvOptimization`.
#' @return `list(k, ruv_k_rule = "sweep_bounded", sweep_k, limit)`, each per assay; `k` is `NA` where the sweep failed.
#' @noRd
boundOmicsRuvSweepK <- function(theObject, ruv_results) {
    slots <- omicsRuvAssaySlots(theObject)
    assays <- methods::slot(theObject, slots$data)
    if (!is.list(ruv_results) || !all(names(assays) %in% names(ruv_results))) {
        abortOmicsRuvFactors("ruv_results must hold the sweep's result of every assay")
    }
    design_samples <- as.character(theObject@design_matrix[[theObject@sample_id]])
    sweep_k <- lapply(ruv_results[names(assays)], function(result) {
        if (isTRUE(result$success) && length(result$best_k) == 1L && !is.na(result$best_k)) as.integer(result$best_k) else NA_integer_
    })
    limit <- lapply(assays, function(assay) calculateAdaptiveMaxK(length(omicsOrdinarySamples(
        intersect(colnames(assay), design_samples), theObject@design_matrix, theObject@sample_id))))
    list(k = Map(function(k, cap) if (is.na(k)) NA_integer_ else min(k, cap), sweep_k, limit), ruv_k_rule = "sweep_bounded",
        sweep_k = sweep_k, limit = limit)
}

#' The RUV-III factors of one assay (KIT-124 S4, `ruvW`): W from the features observed in every sample.
#' @param values Feature-by-sample matrix of the assay.
#' @param replicate_matrix Sample-by-replicate-set matrix M, rows in the order of `values`' columns.
#' @param k Number of factors, or `NA` when it could not be estimated.
#' @param control_ids The supplied controls, or NULL for every feature observed in every sample.
#' @param units The biological unit of each sample on a design with declared technical replicates, or NULL.
#' @param batch_residual_df KIT-314: n - rank([groups, batch]) of the assay's declared batch, or NULL without a batch in the model.
#' @param groups The number of groups of the test (the object's group column). With the groups as the replicate sets it
#'   is the number of replicate sets; on the technical-replicate design (the biological units as the replicate sets,
#'   arms 15 and 16 of simulator S4) it is smaller, and the limits count the groups across the units (decision M28).
#' @return `list(status, reason, reason_class, W, k, control_ids, complete_features)`; `status` is `ok`, `none` (k = 0)
#'   or `refused`; `reason_class` names a refusal by the class the other omics raise for it (KIT-129 item 2):
#'   `ruv_k_above_limit` or `ruv_k_not_estimated`.
#' @noRd
computeOmicsRuvAssayFactors <- function(values, replicate_matrix, k, control_ids = NULL, units = NULL,
                                        groups = ncol(replicate_matrix), batch_residual_df = NULL, left_out = 0L) {
    complete <- rowSums(is.na(values)) == 0L
    y <- t(values[complete, , drop = FALSE])
    ctl <- if (is.null(control_ids)) rep(TRUE, ncol(y)) else colnames(y) %in% control_ids
    result <- function(status, reason = NA_character_, w = NULL, k_used = 0L, reason_class = if (identical(status, "refused")) "ruv_k_above_limit" else NA_character_) {
        list(status = status, reason = reason, reason_class = reason_class, W = w, k = k_used, control_ids = colnames(y)[ctl],
            complete_features = ncol(y))
    }
    if (is.na(k)) return(result("refused", "k could not be estimated", reason_class = "ruv_k_not_estimated"))
    if (k == 0L) return(result("none"))
    # Decision M32: k below the number of controls, as in every omic (at k equal to it the factors fit the controls exactly).
    if (k >= sum(ctl)) {
        return(result("refused", sprintf("k = %d is not below the %d controls observed in every sample", k, sum(ctl))))
    }
    # VAL-1257: a pooled or QC sample is in a replicate set of its own and is not counted by the limits.
    if (k > nrow(y) - left_out - groups - 1L) {
        return(result("refused", sprintf("k = %d leaves no residual degree of freedom (%d samples in %d groups)",
            k, nrow(y) - left_out, groups)))
    }
    # KIT-314: with the declared batch in the model the second limit is n - rank([groups, batch]) - 1 (`batch_residual_df` is
    # n - rank), the same refusal class as the first.
    if (!is.null(batch_residual_df) && k > batch_residual_df - 1L) {
        return(result("refused", sprintf("k = %d leaves no residual degree of freedom beside the groups and the batch (%d samples)",
            k, nrow(y))))
    }
    # The rank RUV-III's replicate sets leave (binding only when the replicate sets are not the groups).
    if (k > nrow(y) - ncol(replicate_matrix)) {
        return(result("refused", sprintf("k = %d is above the %d factors RUV-III can estimate from %d samples in %d replicate sets",
            k, nrow(y) - ncol(replicate_matrix), nrow(y), ncol(replicate_matrix))))
    }
    # Decision M28: with declared technical replicates the biological units, not the injections, limit k.
    if (!is.null(units)) {
        limit <- ruvFactorCountLimit(nrow(y) - left_out, ncol(replicate_matrix) - left_out, groups, sum(ctl), units = length(unique(units)))
        if (k > limit$k_max_units) {
            return(result("refused", sprintf(paste("k = %d is above the limit of %d: the design has technical replicates, so its",
                "%d biological units, not its %d injections, carry the test and need a residual degree of freedom beside the",
                "%d groups"), k, limit$k_max_units, limit$units, nrow(y), groups)))
        }
    }
    # W as `computeRuvCovariates` forms it (KIT-123 R2): the controls centred on their means, times ac' (ac ac')^-1.
    ac <- ruv::RUVIII(Y = y, M = replicate_matrix, ctl = ctl, k = k, return.info = TRUE)$fullalpha[seq_len(k), ctl, drop = FALSE]
    w <- sweep(y[, ctl, drop = FALSE], 2L, colMeans(y[, ctl, drop = FALSE])) %*% t(ac) %*% solve(ac %*% t(ac))
    w <- sweep(w, 2L, colMeans(w))
    dimnames(w) <- list(rownames(y), paste0("W", seq_len(k)))
    result("ok", w = w, k_used = k)
}

#' One corrected assay with each feature's level restored (KIT-123 R2), against the uncorrected values.
#' @noRd
restoreOmicsRuvAssayLevels <- function(corrected_assay, original_values, id_column) {
    samples <- colnames(original_values)
    ids <- as.character(corrected_assay[[id_column]])
    corrected_values <- as.matrix(as.data.frame(corrected_assay[samples], check.names = FALSE))
    rownames(corrected_values) <- ids
    restored <- restoreRuvFeatureLevels(corrected_values, original_values[ids, samples, drop = FALSE])
    corrected_assay[samples] <- as.data.frame(restored, check.names = FALSE)
    corrected_assay
}

#' RUV with the factors in the model, for lipidomics and metabolomics (KIT-127)
#'
#' Per assay: the RUV-III factors W from the features observed in every sample, with the levels of
#' `ruv_grouping_variable` as replicate sets and the design's controls (KIT-124 S4, arms 7 and 8); and the corrected
#' matrix, `ruvIII_C_Varying` with the same replicate sets, k and controls, each feature's level restored. The
#' differential test reads the input object, not the corrected one, with `factors` (`runLipidsDA`, `runMetabolitesDA`):
#' fold changes and p-values come from the uncorrected values with W in the model, and the corrected matrix is for
#' display and export (intensities, heatmaps, PCA, the integration input; KIT-124 design review, M10). The two are
#' different corrections of the same unwanted variation, RUV-III-C's own against the model's fit of W per feature, so
#' a group difference read from the corrected matrix need not equal the model's fold change (up to 0.18 log2 on the
#' audit's data for the features observed in every sample).
#' An assay whose factors cannot be computed under an automatic k rule gets no RUV and a warning of class
#' `omics_ruv_factors_refused`; its record's `reason_class` and the warning name the refusal by the class the other
#' omics raise (`ruv_k_above_limit`, `ruv_k_not_estimated`; KIT-129 item 2). A k the user typed (`"user"`) above an
#' assay's limit stops the run with an error of class `ruv_k_above_limit` and `ruv_k_refused`, as in classic proteomics
#' and transcriptomics (decision M31).
#'
#' @param theObject A `LipidomicsAssayData` or `MetaboliteAssayData` object (log2 values, missing values kept).
#' @param ruv_design `"groups_all_features"`: every feature observed in every sample is a control.
#'   `"supplied_controls"`: the features of `ruv_control_ids` are the controls, and are not tested (the names of
#'   KIT-129 section 1e). `"first_pass_nulls"` (decision M7; arms 5 and 23 of simulator S4): the features outside the
#'   25% most significant of a first test without RUV (`omicsRuvFirstPassControls`) are the controls, and are tested
#'   like every other feature; the estimated count and the separation rule are both defined for it.
#' @param ruv_k The number of factors: a whole number of 0 or more, or one per assay by name. No default under
#'   `"user"` and `"sweep_bounded"`; not given (or NULL) under `"num_sv_be"`. 0 is no RUV; `NA` (a k that could not be
#'   estimated) refuses the assay.
#' @param ruv_k_rule Where k comes from, recorded with it: `"num_sv_be"` (the estimated count per assay, by the shared
#'   resolver: `estimateRuvFactorCount` with 200 permutations on the assay's features observed in every sample, the
#'   groups removed, or the biological units on a design with declared technical replicates; KIT-129 item 3, decisions
#'   M28, M30), `"user"` or `"sweep_bounded"` (`boundOmicsRuvSweepK`, or the separation rule on the first pass's
#'   controls). `"sweep_bounded"` is refused with `"groups_all_features"`: that k was not measured with all features as
#'   controls. An assay whose count cannot be
#'   estimated is refused as any other (no RUV, the warning), with the count's reason. This kernel keeps its own limit
#'   on k and its refusal mode (an assay refused, not the run): the resolver is given no limit.
#' @param ruv_k_seed The estimated count's seed (recorded with it).
#' @param ruv_batch_column KIT-314: `"batch"` when the DA carries the declared batch beside the factors (the design
#'   `groups_all_features_batch`): the batch must be estimable beside the groups on each assay's samples (`omicBatchDeclaration`,
#'   else `prot_ruv_batch_not_estimable`), and k is limited by n - rank([groups, batch]) - 1 (`ruv_k_above_limit`). W never
#'   carries the batch. NULL: the designs as before.
#' @param ruv_first_pass_control_share,ruv_first_pass_control_min KIT-313, `"first_pass_nulls"` only: the share of the
#'   features kept as controls and the fewest kept; NULL is the earlier rule (75 percent, no floor).
#' @param ruv_control_ids For `"supplied_controls"`: the control feature ids per assay, by assay name. A
#'   supplied control with a missing value is used neither for W nor for the correction; it is named in a warning of
#'   class `omics_ruv_controls_incomplete` and in `controls_left_out`, and is still not tested.
#' @param ruv_grouping_variable The design column whose levels are the replicate sets; the object's group column
#'   when NULL. The declared technical-replicate column gives the technical-replicate design (the biological units as
#'   the replicate sets, arms 15 and 16 of simulator S4): k is then limited by the units and the groups across them
#'   (decision M28), not by the units counted as groups.
#' @return `list(corrected, factors, parameters)`: `corrected` the object with the corrected assays, its `args`
#'   stamped with `ruv_design`, `ruv_grouping_variable`, `ruv_number_k` (the key `ruvIII_C_Varying` writes) and `ctrl` when an assay was corrected (the DA
#'   refuses a stamped object together with factors, class `omics_ruv_object_already_corrected`); `factors` per
#'   assay `list(assay, status, reason, reason_class, W, k, k_requested, ruv_k_rule, ruv_k_estimate, k_estimate, control_ids, control_count, controls_left_out,
#'   complete_features, not_tested, ruv_design, ruv_grouping_variable)`, `W` a sample-by-k matrix or NULL,
#'   `k_estimate` the count's record for `plotRuvFactorCount` (NULL under the other rules);
#'   `parameters` the arguments.
#' @noRd
runOmicsRuvFactors <- function(theObject, ruv_design, ruv_k, ruv_k_rule, ruv_control_ids = NULL,
                               ruv_grouping_variable = NULL, ruv_k_seed = RUV_FACTOR_COUNT_SEED, ruv_batch_column = NULL,
                               ruv_first_pass_control_share = NULL, ruv_first_pass_control_min = NULL) {
    slots <- omicsRuvAssaySlots(theObject)
    if (missing(ruv_design) || !is.character(ruv_design) || length(ruv_design) != 1L || !ruv_design %in% names(omicsRuvFactorsDesigns)) {
        abortOmicsRuvFactors(sprintf("ruv_design must be one of: %s", paste(names(omicsRuvFactorsDesigns), collapse = ", ")))
    }
    if (missing(ruv_k_rule) || !is.character(ruv_k_rule) || length(ruv_k_rule) != 1L || !ruv_k_rule %in% RUV_K_RULES) {
        abortOmicsRuvFactors("ruv_k_rule must be \"num_sv_be\", \"user\" or \"sweep_bounded\"")
    }
    counted <- identical(ruv_k_rule, "num_sv_be")
    if (counted && !missing(ruv_k) && !is.null(ruv_k)) abortOmicsRuvFactors("ruv_k is not given with ruv_k_rule = \"num_sv_be\": the count gives k")
    if (!counted && missing(ruv_k)) abortOmicsRuvFactors("ruv_k has no default: give the number of factors")
    if (!checkmate::test_int(ruv_k_seed)) abortOmicsRuvFactors("ruv_k_seed must be a whole number")
    assays <- methods::slot(theObject, slots$data)
    id_column <- methods::slot(theObject, slots$id)
    design <- as.data.frame(theObject@design_matrix)
    sample_id <- theObject@sample_id
    grouping <- ruv_grouping_variable %||% theObject@group_id
    if (!is.character(grouping) || length(grouping) != 1L || !grouping %in% colnames(design)) {
        abortOmicsRuvFactors("ruv_grouping_variable must name a column of the design")
    }
    if (anyNA(design[[grouping]])) {
        abortOmicsRuvFactors(sprintf("the design column '%s' has missing values: every sample needs a replicate set", grouping))
    }
    if (!length(assays) || is.null(names(assays)) || !all(nzchar(names(assays)))) abortOmicsRuvFactors("the object needs named assays")
    supplied <- identical(ruv_design, "supplied_controls")
    first_pass <- identical(ruv_design, "first_pass_nulls")
    if (!supplied && !is.null(ruv_control_ids)) abortOmicsRuvFactors("ruv_control_ids is for ruv_design = \"supplied_controls\" only")
    if (!first_pass && !(is.null(ruv_first_pass_control_share) && is.null(ruv_first_pass_control_min))) {
        abortOmicsRuvFactors("the first-pass share and floor are for ruv_design = \"first_pass_nulls\" only")
    }
    if (supplied && !(is.list(ruv_control_ids) && all(names(assays) %in% names(ruv_control_ids)))) {
        abortOmicsRuvFactors("ruv_design = \"supplied_controls\" needs ruv_control_ids for every assay, by assay name")
    }
    # Audit F1: the bounded sweep's k was never measured with all features as controls (KIT-129 brings the estimate).
    if (identical(ruv_design, "groups_all_features") && identical(ruv_k_rule, "sweep_bounded")) {
        abortOmicsRuvFactors("ruv_k_rule = \"sweep_bounded\" is refused with ruv_design = \"groups_all_features\": that k was not validated for it")
    }
    k_requested <- if (counted) stats::setNames(rep(list(NA_integer_), length(assays)), names(assays)) else
        resolveOmicsRuvFactorsK(ruv_k, names(assays))
    design_samples <- as.character(design[[sample_id]])

    values <- list()
    factors <- list()
    excluded <- list()
    by_cause <- omicsRuvFallbackCurrent()
    for (assay_name in names(assays)) {
        values[[assay_name]] <- omicsRuvAssayValues(assays[[assay_name]], id_column, design_samples, assay_name)
        # KIT-242 Part B (VAL-242 OD-1 (c), items iv to vi): under the current rule a sample with no value in the assay is
        # left out of its factors, W and its DA (`applyOmicsRuvFactorsToDaInput`), and stays empty in the corrected assay.
        if (by_cause) {
            empty <- colSums(is.finite(values[[assay_name]])) == 0L
            if (any(empty)) {
                excluded[[assay_name]] <- colnames(values[[assay_name]])[empty]
                values[[assay_name]] <- values[[assay_name]][, !empty, drop = FALSE]
            }
        }
        control_ids <- if (supplied) as.character(ruv_control_ids[[assay_name]])
        absent <- setdiff(control_ids, rownames(values[[assay_name]]))
        if (supplied && (!length(control_ids) || length(absent))) {
            abortOmicsRuvFactors(sprintf("assay '%s': %s", assay_name, if (!length(control_ids)) "no control ids supplied" else
                sprintf("%d supplied control(s) are not in the assay: %s", length(absent), paste(utils::head(absent, 3L), collapse = ", "))))
        }
        samples <- colnames(values[[assay_name]])
        # VAL-1257: controls, k and the limits are decided on the ordinary samples (`assay_design`, `estimating`).
        every_design <- design[match(samples, design_samples), , drop = FALSE]
        estimating <- omicsDesignSampleRoles(every_design) == "sample"
        assay_design <- every_design[estimating, , drop = FALSE]
        estimating_values <- values[[assay_name]][, estimating, drop = FALSE]
        if (first_pass) {
            control_ids <- if (inherits(theObject, "LipidomicsAssayData")) {
                omicsRuvFirstPassControls(estimating_values, assay_design, sample_id, theObject@group_id,
                    theObject@technical_replicate_id, fitLipidDaAssayModel, applyLipidDaContrasts, ruv_first_pass_control_share,
                    ruv_first_pass_control_min)
            } else {
                omicsRuvFirstPassControls(estimating_values, assay_design, sample_id, theObject@group_id,
                    theObject@technical_replicate_id, fitMetabDaAssayModel, applyMetabDaContrasts, ruv_first_pass_control_share,
                    ruv_first_pass_control_min)
            }
        }
        batch_declaration <- if (!is.null(ruv_batch_column)) {
            if (!identical(ruv_batch_column, "batch")) abortOmicsRuvFactors("the batch column is `batch`")
            assertProtRuvBatchEstimable(assay_design, theObject@group_id)
        }
        replicate_matrix <- getRuvIIIReplicateMatrixHelper(every_design, !!rlang::sym(sample_id), !!rlang::sym(grouping))
        technical <- resolveProtTechnicalReplicateBlock(assay_design, theObject@group_id, theObject@technical_replicate_id)
        units <- if (isTRUE(technical$technical)) technical$block
        # The groups of the test, counted apart from the replicate sets (the technical-replicate design: the units).
        groups <- if (isTRUE(theObject@group_id %in% colnames(assay_design))) {
            length(unique(as.character(assay_design[[theObject@group_id]])))
        } else ncol(replicate_matrix) - sum(!estimating)
        # KIT-129 item 3: the estimated count per assay by the shared resolver (no limit there: this kernel's own limit
        # refuses the assay below). An assay the count cannot be made on is refused with the count's reason.
        counted_k <- if (counted) tryCatch(resolveRuvFactorCount("num_sv_be",
            if (supplied) "supplied_list" else if (first_pass) {
                if (is.null(ruv_first_pass_control_share)) "first_pass_drop_top_25" else RUV_FIRST_PASS_RULE
            } else "all_features",
            list(k_max = .Machine$integer.max), estimate_count = \() estimateRuvFactorCount(estimating_values,
                assay_design[[grouping]], seed = ruv_k_seed, technical_replicates = isTRUE(technical$technical), units = units)),
            ruv_factor_count_unavailable = \(e) e)
        k_assay <- if (!counted) k_requested[[assay_name]] else if (inherits(counted_k, "condition")) NA_integer_ else counted_k$k
        record <- computeOmicsRuvAssayFactors(values[[assay_name]], replicate_matrix[samples, , drop = FALSE],
            k_assay, control_ids, units = units, groups = groups, batch_residual_df = batch_declaration$residual_df,
            left_out = sum(!estimating))
        if (inherits(counted_k, "condition")) {
            record$reason <- conditionMessage(counted_k)
            record$reason_class <- class(counted_k)[[1L]]
        }
        # Decision M31: a k the user typed above the assay's limit stops the run, as in classic proteomics and
        # transcriptomics; under an automatic rule the assay is analysed without RUV, with the warning below.
        # KIT-314 (ticket 3.3, audit F11): where the batch limit binds, an estimated k is refused as well, never replaced.
        batch_limit_binds <- !is.null(batch_declaration) && isTRUE(k_assay > batch_declaration$residual_df - 1L)
        if ((identical(ruv_k_rule, "user") || batch_limit_binds) && identical(record$status, "refused") &&
            identical(record$reason_class, "ruv_k_above_limit")) {
            cli::cli_abort(c("the number of unwanted factors (k) is refused: assay {.val {assay_name}}: {record$reason}",
                i = if (identical(ruv_k_rule, "user")) "give a smaller k, or choose the estimated count" else
                    "the batch leaves too few residual degrees of freedom: use the batch alone in the model, or give a smaller k"),
                class = c("ruv_k_above_limit", "ruv_k_refused"), call = NULL)
        }
        if (counted && identical(record$status, "none")) record$reason <- counted_k$reason
        factors[[assay_name]] <- c(list(assay = assay_name, status = record$status, reason = record$reason,
            reason_class = record$reason_class, W = record$W, k = record$k,
            k_requested = k_requested[[assay_name]], ruv_k_rule = ruv_k_rule,
            ruv_k_estimate = if (counted && !inherits(counted_k, "condition")) counted_k$k_estimate else NA_integer_,
            k_estimate = if (counted && !inherits(counted_k, "condition")) counted_k$estimate, control_ids = record$control_ids,
            control_count = length(record$control_ids), controls_left_out = if (supplied) setdiff(control_ids, record$control_ids) else character(),
            complete_features = record$complete_features,
            not_tested = if (supplied) control_ids else character(), ruv_design = ruv_design, ruv_grouping_variable = grouping),
            if (!is.null(ruv_batch_column)) list(ruv_batch_column = ruv_batch_column))
        if (length(excluded[[assay_name]])) factors[[assay_name]]$samples_excluded <- excluded[[assay_name]]
    }
    # Audit F9: a supplied control with a missing value is no control, for W and for the correction alike.
    left_out <- Filter(length, lapply(factors, `[[`, "controls_left_out"))
    if (length(left_out)) {
        rlang::warn(c("supplied controls with missing values are not used as controls (they are still not tested)",
            stats::setNames(sprintf("%s: %s", names(left_out), vapply(left_out, paste, "", collapse = ", ")), rep("x", length(left_out)))),
            class = "omics_ruv_controls_incomplete")
    }
    refused <- Filter(function(record) identical(record$status, "refused"), factors)
    if (length(refused)) {
        rlang::warn(c("RUV factors could not be computed for some assays; they are analysed without RUV",
            stats::setNames(sprintf("%s: %s (%s)", names(refused), vapply(refused, `[[`, "", "reason"),
                vapply(refused, `[[`, "", "reason_class")), rep("x", length(refused)))),
            class = "omics_ruv_factors_refused")
    }

    # The corrected matrix: today's method on the assays that have factors, with the same replicate sets, k and controls.
    corrected <- theObject
    to_correct <- names(Filter(function(record) identical(record$status, "ok"), factors))
    if (length(to_correct)) {
        subset_object <- theObject
        methods::slot(subset_object, slots$data) <- assays[to_correct]
        correction_controls <- lapply(stats::setNames(to_correct, to_correct), function(assay_name) {
            if (supplied || first_pass) factors[[assay_name]]$control_ids else rownames(values[[assay_name]])
        })
        # KIT-224: the method runs under the earlier levels rule, so that the levels are restored once, below.
        # KIT-242: a correction that fails by cause stops with this kernel's own class.
        result <- tryCatch(withr::with_options(list(MultiScholaR.ruv_feature_levels = workflowReplayRuleMarkers$ruv_feature_levels$earlier),
            ruvIII_C_Varying(subset_object, ruv_grouping_variable = grouping, ruv_number_k = lapply(factors[to_correct], `[[`, "k"),
                ctrl = correction_controls)),
            omics_ruv_failed = function(e) rlang::abort(sprintf("the RUV-III correction returned no corrected values for assay '%s' or for one of its samples",
                paste(e$assay, collapse = ", ")), class = "omics_ruv_correction_failed", parent = e, call = NULL))
        result_assays <- methods::slot(result, slots$data)
        for (assay_name in to_correct) {
            corrected_assay <- result_assays[[assay_name]]
            if (is.null(corrected_assay) || identical(corrected_assay, assays[[assay_name]]) ||
                !all(colnames(values[[assay_name]]) %in% colnames(corrected_assay))) {
                rlang::abort(sprintf("the RUV-III correction returned no corrected values for assay '%s' or for one of its samples", assay_name),
                    class = "omics_ruv_correction_failed", call = NULL)
            }
            assays[[assay_name]] <- restoreOmicsRuvAssayLevels(corrected_assay, values[[assay_name]], id_column)
        }
        methods::slot(corrected, slots$data) <- assays
        # Audit F3: the corrected object records its correction, under the keys `ruvIII_C_Varying` writes, and the design.
        corrected@args$ruv_design <- ruv_design
        corrected@args$ruv_grouping_variable <- grouping
        corrected@args$ruv_number_k <- lapply(factors, `[[`, "k")
        corrected@args$ctrl <- correction_controls
    }
    list(corrected = corrected, factors = factors,
        parameters = c(list(ruv_design = ruv_design, ruv_k = k_requested, ruv_k_rule = ruv_k_rule,
            ruv_k_seed = if (counted) as.integer(ruv_k_seed) else NA_integer_,
            ruv_control_ids = ruv_control_ids, ruv_grouping_variable = grouping),
            if (!is.null(ruv_batch_column)) list(ruv_batch_column = ruv_batch_column)))
}

#' The separation rule for k per assay on a design's own controls (KIT-129 fifth pass item 4), as simulator S4 computes
#' it for arm 22 (the supplied standards) and arm 5 (the first pass's controls), `elbowK`: today's rule on a given control
#' set, `ruvCancor` on the object prepared as the sweep prepares it (`prepareOmicsRuvCancorObject`) with those controls,
#' then `findBestKElbow`. The run path hands the k to `runOmicsRuvFactors` under `"sweep_bounded"`; an assay whose rule
#' gives no k (`NA`) is refused there, as any other (no RUV, the warning).
#' @param theObject The normalised `LipidomicsAssayData` or `MetaboliteAssayData` object.
#' @param ruv_design `"supplied_controls"` or `"first_pass_nulls"`.
#' @param ruv_control_ids For `"supplied_controls"`: the controls per assay, by assay name.
#' @param ruv_grouping_variable The grouping column of the plot (the replicate sets' column).
#' @param first_pass_share,first_pass_min KIT-313: the first-pass variant's share and floor, NULL for the earlier rule.
#' @return `list(k, plots, controls)`, each per assay: `k` a whole number or `NA`, `plots` the canonical-correlation plot.
#' @noRd
omicsRuvSeparationRuleK <- function(theObject, ruv_design, ruv_control_ids = NULL, ruv_grouping_variable = NULL,
                                    first_pass_share = NULL, first_pass_min = NULL) {
    if (!checkmate::test_choice(ruv_design, c("supplied_controls", "first_pass_nulls"))) {
        abortOmicsRuvFactors("the separation rule is defined for the designs supplied_controls and first_pass_nulls only")
    }
    slots <- omicsRuvAssaySlots(theObject)
    assays <- methods::slot(theObject, slots$data)
    id_column <- methods::slot(theObject, slots$id)
    design <- as.data.frame(theObject@design_matrix)
    design_samples <- as.character(design[[theObject@sample_id]])
    grouping <- ruv_grouping_variable %||% theObject@group_id
    lipid <- inherits(theObject, "LipidomicsAssayData")
    controls <- lapply(stats::setNames(names(assays), names(assays)), function(assay_name) {
        if (identical(ruv_design, "supplied_controls")) return(as.character(ruv_control_ids[[assay_name]]))
        values <- omicsRuvAssayValues(assays[[assay_name]], id_column, design_samples, assay_name)
        assay_design <- design[match(colnames(values), design_samples), , drop = FALSE]
        estimating <- omicsDesignSampleRoles(assay_design) == "sample"
        values <- values[, estimating, drop = FALSE]
        assay_design <- assay_design[estimating, , drop = FALSE]
        omicsRuvFirstPassControls(values, assay_design, theObject@sample_id, theObject@group_id, theObject@technical_replicate_id,
            if (lipid) fitLipidDaAssayModel else fitMetabDaAssayModel, if (lipid) applyLipidDaContrasts else applyMetabDaContrasts,
            first_pass_share, first_pass_min)
    })
    plots <- ruvCancor(prepareOmicsRuvCancorObject(theObject, slots$data, slots$id), ctrl = controls, ruv_grouping_variable = grouping)
    plots <- lapply(stats::setNames(names(assays), names(assays)), function(assay) {
        if (is.list(plots) && assay %in% names(plots)) plots[[assay]] else plots
    })
    list(k = lapply(plots, function(plot) as.integer(findBestKElbow(plot))), plots = plots, controls = controls)
}

#' Stop when an object this kernel has corrected is given to the DA together with factors: W in the model of
#' corrected values removes the unwanted variation twice (audit F3).
#' @noRd
refuseOmicsRuvCorrectedObject <- function(theObject) {
    if (is.null(theObject@args$ruv_design)) return(invisible(NULL))
    rlang::abort(paste("theObject is the corrected object of runOmicsRuvFactors(); with ruv_factors the DA reads the",
        "uncorrected object"), class = c("omics_ruv_object_already_corrected", "omics_ruv_factors_invalid"), call = NULL)
}

#' The tested features with no value in one whole group, by feature and group (audit F5).
#' @return A data frame with the columns `feature` and `group`, in the matrix's row order; no row when none.
#' @noRd
findOmicsRuvUnobservedGroups <- function(expr_matrix, design_matrix, sample_id_col, group_col) {
    samples <- as.character(design_matrix[[sample_id_col]])
    common <- intersect(colnames(expr_matrix), samples)
    groups <- if (is.null(group_col)) character() else as.character(design_matrix[[group_col]])[match(common, samples)]
    levels <- unique(groups[!is.na(groups)])
    if (!nrow(expr_matrix) || !length(levels)) return(data.frame(feature = character(), group = character(), stringsAsFactors = FALSE))
    seen <- is.finite(expr_matrix[, common, drop = FALSE])
    at <- which(do.call(cbind, lapply(levels, function(level) rowSums(seen[, groups %in% level, drop = FALSE]) == 0L)), arr.ind = TRUE)
    at <- at[order(at[, 1L], at[, 2L]), , drop = FALSE]
    data.frame(feature = rownames(expr_matrix)[at[, 1L]], group = levels[at[, 2L]], stringsAsFactors = FALSE)
}

#' One assay's DA input with the RUV factors in the model (KIT-124 S4, `testWithW` and `daKernel`)
#'
#' The supplied controls are left out of the test; the W columns are added to the design and to the formula. A
#' feature is left out only when its observed samples cannot estimate a W coefficient (the fit would then compare
#' its groups without the adjustment); those features are counted in a warning of class
#' `omics_ruv_features_not_tested` and named in `not_tested`. A feature with no value in one whole group is kept:
#' limma leaves that group's coefficient missing for it and tests it in the comparisons between the groups where it
#' is observed, and it is listed in `not_observed` (the user's decision of 2026-11-18 on audit F5; KIT-124 design
#' review, M9). This departs from the kernel of KIT-124's simulator, which left out every feature that could not
#' estimate all coefficients of the model; the two rules agree where every feature is observed in every group, which
#' is the data the simulator's arms 7 and 8 were scored on. With W in the model the DA forms each comparison's standard
#' error exactly per feature (`runOmicsRuvFactorsDaKernel`, decision M29); limma's contrast step alone would form it
#' from the full design's correlations, approximately for a feature with missing values. An assay without factors (k = 0 or refused) keeps the design and the formula. A model that leaves no residual degree
#' of freedom on the assay's samples is not refused (KIT-331, VAL-814): the DA reports the fold changes and tests nothing.
#' @param expr_matrix Feature-by-sample matrix of uncorrected values.
#' @param design_matrix,formula_string,sample_id_col As the DA kernel reads them.
#' @param group_col The design's group column, for `not_observed`; NULL lists nothing.
#' @param assay_factors The assay's entry of `runOmicsRuvFactors()$factors`. KIT-314: an entry that names `ruv_batch_column`
#'   adds that design column to the formula once, after W (`protRuvBatchFormula`), checks the declared batch estimable beside
#'   the groups on the assay's samples, and, with `contrast_strings` (the DA's contrasts), leaves out and lists
#'   (`not_tested$batch_not_estimable`) a feature whose observed samples lose contrast estimability under the batch
#'   (`ruvBatchInestimableFeatures`); the batch is never a W column.
#' @param contrast_strings KIT-314: the contrasts, for that per-feature rule (required with a batch).
#' @param assay_name The assay's name; the factors of another assay are refused.
#' @return `list(expr_matrix, design_matrix, formula_string, not_estimable, not_tested, not_observed)`: `not_tested`
#'   is `list(supplied_controls, not_estimable)`, feature ids; `not_observed` a data frame of `feature` and `group`.
#' @noRd
applyOmicsRuvFactorsToDaInput <- function(expr_matrix, design_matrix, formula_string, sample_id_col, assay_factors,
                                          assay_name, group_col = NULL, technical_replicate_id = NULL, contrast_strings = NULL) {
    if (!is.list(assay_factors) || !all(c("assay", "status", "W", "not_tested") %in% names(assay_factors))) {
        abortOmicsRuvFactors(sprintf("ruv_factors holds no RUV factors for assay '%s'", assay_name))
    }
    if (!identical(assay_factors$assay, assay_name)) {
        abortOmicsRuvFactors(sprintf("the RUV factors of assay '%s' were given for assay '%s'", assay_factors$assay, assay_name))
    }
    supplied_controls <- intersect(rownames(expr_matrix), assay_factors$not_tested)
    expr_matrix <- expr_matrix[!rownames(expr_matrix) %in% assay_factors$not_tested, , drop = FALSE]
    w <- assay_factors$W
    batch_column <- assay_factors[["ruv_batch_column", exact = TRUE]]
    if (is.null(w) && is.null(batch_column)) {
        return(list(expr_matrix = expr_matrix, design_matrix = design_matrix, formula_string = formula_string,
            not_estimable = character(), not_tested = list(supplied_controls = supplied_controls, not_estimable = character()),
            not_observed = findOmicsRuvUnobservedGroups(expr_matrix, design_matrix, sample_id_col, group_col)))
    }
    # KIT-242 Part B (item v): a sample left out of the assay's factors for having no value there is left out of its DA.
    if (length(assay_factors$samples_excluded)) {
        expr_matrix <- expr_matrix[, !colnames(expr_matrix) %in% assay_factors$samples_excluded, drop = FALSE]
        design_matrix <- design_matrix[!as.character(design_matrix[[sample_id_col]]) %in% assay_factors$samples_excluded, , drop = FALSE]
    }
    samples <- as.character(design_matrix[[sample_id_col]])
    w_names <- colnames(w) %||% character()
    if (!is.null(batch_column)) {
        if (!batch_column %in% colnames(design_matrix)) {
            abortOmicsRuvFactors(sprintf("assay '%s': the declared batch column `%s` is not in the design", assay_name, batch_column))
        }
        if (!is.null(group_col)) assertProtRuvBatchEstimable(design_matrix, group_col)
    }
    absent <- if (length(w_names)) setdiff(intersect(colnames(expr_matrix), samples), rownames(w))
    if (length(absent)) {
        abortOmicsRuvFactors(sprintf("assay '%s': the RUV factors have no row for sample(s): %s", assay_name,
            paste(utils::head(absent, 3L), collapse = ", ")))
    }
    if (any(w_names %in% colnames(design_matrix))) {
        abortOmicsRuvFactors(sprintf("the design already has a column named %s", paste(intersect(w_names, colnames(design_matrix)), collapse = ", ")))
    }
    for (name in w_names) design_matrix[[name]] <- unname(w[match(samples, rownames(w)), name])
    if (length(w_names)) formula_string <- paste(formula_string, "+", paste(w_names, collapse = " + "))
    if (!is.null(batch_column)) formula_string <- protRuvBatchFormula(formula_string, batch_column)
    design_matrix <- ruvBatchFactorDesign(asOmicsDesignLabels(design_matrix), batch_column)
    not_estimable <- character()
    batch_not_estimable <- character()
    model_design <- as.data.frame(design_matrix)
    rownames(model_design) <- samples
    model_formula <- stats::as.formula(formula_string)
    x <- stats::model.matrix(model_formula, stats::model.frame(model_formula, model_design))
    x_assign <- attr(x, "assign")
    common <- intersect(colnames(expr_matrix), rownames(x))
    x <- x[common, , drop = FALSE]
    # Audit F2: the kernel's bound on k counts the replicate sets; the fitted model can hold more (covariates).
    # KIT-331 (VAL-814): a model that leaves no residual degree of freedom is not refused here: the DA reports the fold
    # changes and tests nothing.
    residual_df <- nrow(x) - qr(x)$rank
    # Decision M28: with declared technical replicates the biological units carry the test (the block), so the model needs
    # a residual degree of freedom between the units too.
    technical <- if (!is.null(group_col) && !is.null(technical_replicate_id))
        resolveProtTechnicalReplicateBlock(model_design[common, , drop = FALSE], group_col, technical_replicate_id)
    unit_df <- if (isTRUE(technical$technical)) ruvUnitResidualDf(x, technical$block) else NA_integer_
    # KIT-331 (VAL-814): no residual degree of freedom between the units is not refused either; the fit then tests nothing
    # (`daUnitsHaveNoResidualDf`), and the technical replicates are never treated as independent samples.
    if (anyNA(expr_matrix)) {
        seen <- is.finite(expr_matrix[, common, drop = FALSE])
        pattern <- apply(seen, 1L, function(row) paste(which(row), collapse = ","))
        # A W coefficient is estimable when its column is not in the span of the model's other columns on the
        # feature's observed samples (audit F5: a group without values does not leave the feature out).
        estimable <- vapply(split(seq_len(nrow(seen)), pattern), function(rows) {
            x_seen <- x[seen[rows[[1L]], ], , drop = FALSE]
            rank_all <- qr(x_seen)$rank
            all(vapply(w_names, function(name) qr(x_seen[, colnames(x_seen) != name, drop = FALSE])$rank < rank_all, logical(1L)))
        }, logical(1L))
        # Matched by name: a feature with no value at all has the empty pattern, which `[` never matches (KIT-127 found
        # and left: it was kept as an NA row and the fit failed the assay); it estimates nothing and is not tested.
        keep <- unname(estimable[match(pattern, names(estimable))])
        not_estimable <- rownames(expr_matrix)[!keep]
        no_value <- sum(!nzchar(pattern))
        expr_matrix <- expr_matrix[keep, , drop = FALSE]
        if (length(not_estimable)) {
            rlang::warn(sprintf(paste("assay '%s': %d feature(s) have too few values to estimate the RUV factors' coefficients",
                "and are not tested%s"), assay_name, length(not_estimable),
                if (no_value) sprintf(" (%d with no value in any sample)", no_value) else ""), class = "omics_ruv_features_not_tested")
        }
        # KIT-314 (ticket 3.3, missing values): a feature whose observed samples lose estimability of a contrast under the batch
        # term is not tested, and is listed with the reason "batch not estimable for this feature".
        if (!is.null(batch_column)) {
            if (is.null(contrast_strings)) abortOmicsRuvFactors("the per-feature batch rule needs the contrasts of the test")
            term <- match(batch_column, attr(stats::terms(model_formula), "term.labels"))
            contrast_matrix <- limma::makeContrasts(contrasts = contrast_strings, levels = colnames(x))
            batch_not_estimable <- ruvBatchInestimableFeatures(expr_matrix[, common, drop = FALSE], x, contrast_matrix,
                colnames(x)[x_assign %in% term])
            expr_matrix <- expr_matrix[!rownames(expr_matrix) %in% batch_not_estimable, , drop = FALSE]
        }
    }
    list(expr_matrix = expr_matrix, design_matrix = design_matrix, formula_string = formula_string, not_estimable = not_estimable,
        not_tested = c(list(supplied_controls = supplied_controls, not_estimable = not_estimable),
            if (!is.null(batch_column)) list(batch_not_estimable = batch_not_estimable)),
        not_observed = findOmicsRuvUnobservedGroups(expr_matrix, design_matrix, sample_id_col, group_col))
}

#' The DA kernel's call with the assay's RUV factors in the model (KIT-129 B1): when the technical replicates'
#' correlation cannot be estimated, the refusal names k. The kernel's bound on k counts the replicate sets over the
#' injections, not the biological units, so a k within it can leave the units' correlation inestimable; the run's
#' handler (KIT-128) then records the assay as failed as for any other failure, with this message.
#' @param expr The DA kernel's call (evaluated here).
#' @param assay_factors The assay's entry of `runOmicsRuvFactors()$factors`, or NULL without RUV factors.
#' @return The value of `expr`. A failure of class `omics_da_block_correlation_failed` with k > 0 is raised again with
#'   k in its message and the class `omics_ruv_k_block_correlation_failed` added; every other condition passes unchanged.
#' @noRd
withOmicsRuvKOnBlockFailure <- function(expr, assay_factors) {
    k <- if (is.list(assay_factors) && !is.null(assay_factors$W)) ncol(assay_factors$W) else 0L
    if (k < 1L) return(expr)
    tryCatch(expr, omics_da_block_correlation_failed = function(e) {
        rlang::abort(sprintf("with k = %d RUV factors in the model, %s; use fewer factors", k, conditionMessage(e)),
            class = c("omics_ruv_k_block_correlation_failed", "omics_da_block_correlation_failed"), call = NULL)
    })
}

#' The unit-level estimability gates of an averaged omics fit (KIT-434, I434-03): a feature that loses a W or a batch coefficient
#' on the units is not tested (its unit values are set to missing) and the record counts it. A fit that is not averaged is
#' returned as it is.
#' @param fit The assay's fit. @param data The matrix the fit was made from. @param contrast_strings The contrasts of the test.
#' @param formula_string The formula of the fit.
#' @param assay_factors The assay's entry of the RUV factors (its `ruv_batch_column` names the batch).
#' @noRd
gateOmicsAveragedFit <- function(fit, data, contrast_strings, formula_string, assay_factors = NULL) {
    if (!isTRUE(fit$replicate_averaging$replicates_averaged)) return(fit)
    unit_data <- averageReplicateData(data[, names(fit$replicate_averaging$unit_of_sample), drop = FALSE],
        fit$replicate_averaging$unit_of_sample)
    batch_column <- assay_factors[["ruv_batch_column", exact = TRUE]]
    batch_columns <- if (is.null(batch_column)) character() else
        colnames(fit$design)[attr(fit$design, "assign") %in% match(batch_column, attr(stats::terms(stats::as.formula(
            protRuvBatchFormula(formula_string, batch_column))), "term.labels"))]
    gated <- gateAveragedUnitFit(fit, unit_data, fit$design, batch_columns,
        limma::makeContrasts(contrasts = contrast_strings, levels = colnames(fit$design)))
    fit <- gated$fit
    fit$replicate_averaging$unit_not_tested_w <- gated$w
    fit$replicate_averaging$unit_not_tested_batch <- gated$batch
    fit
}

#' The DA kernel of an assay with RUV factors in the model (decision M29)
#'
#' The kernel's two halves as `runTestsContrastsLipidDA` and `runTestsContrastsMetabDA` call them, with each
#' comparison's standard error exact per feature (`ruvExactContrastsFit`, the exactness round's arm 25): with W in the
#' model, `limma::contrasts.fit` only approximates it for a feature with missing values. The technical-replicate block
#' (when the fit used one) is the fit half's, with its consensus correlation. An assay without factors and without the declared
#' batch (`ruv_batch_se`) keeps the exported kernel.
#' @param fitFn,applyFn The omic's fit and contrast halves (`fitLipidDaAssayModel` and `applyLipidDaContrasts`, or the
#'   metabolomics pair).
#' @param data,contrast_strings,design_matrix,formula_string,sample_id_col,treat_lfc_cutoff,eBayes_trend,eBayes_robust,group_id,technical_replicate_id
#'   As `runTestsContrastsLipidDA`.
#' @return The value of `applyFn`.
#' @noRd
runOmicsRuvFactorsDaKernel <- function(fitFn, applyFn, data, contrast_strings, design_matrix, formula_string, sample_id_col,
                                       treat_lfc_cutoff, eBayes_trend, eBayes_robust, group_id, technical_replicate_id,
                                       assay_factors = NULL) {
    fit <- fitFn(data, design_matrix, formula_string, sample_id_col, group_id, technical_replicate_id)
    fit <- gateOmicsAveragedFit(fit, data, contrast_strings, formula_string, assay_factors)
    applyFn(fit, contrast_strings, treat_lfc_cutoff, eBayes_trend, eBayes_robust,
        contrastsFitFn = omicsRuvExactContrastsFitFn(fit, data, design_matrix, sample_id_col, group_id, technical_replicate_id))
}

#' The exact contrast step of an assay fit with RUV factors in the model (decision M29): `ruvExactContrastsFit` with the
#' refit of the fit's own model, on the fit's samples, with the fit half's technical-replicate block and consensus
#' correlation when it used one. Shared by the kernel (`runOmicsRuvFactorsDaKernel`) and the contrast declaration of
#' the run path (`omicsDaContrastOperation(binding, "declared")`, KIT-129 integration item 1).
#' @param fit The fit half's fit (`fitLipidDaAssayModel` or `fitMetabDaAssayModel`).
#' @param data,design_matrix,sample_id_col,group_id,technical_replicate_id What the fit half was given.
#' @return `function(fit, contrasts)` for the contrast half's `contrastsFitFn`.
#' @noRd
omicsRuvExactContrastsFitFn <- function(fit, data, design_matrix, sample_id_col, group_id, technical_replicate_id) {
    block <- NULL
    averaged <- isTRUE(fit$replicate_averaging$replicates_averaged)
    if (averaged) {
        # KIT-434 (B1): the fit is at unit level (`fit$design` has one row per unit); the refit runs on the unit means of
        # the same samples, with no block. The unit map is the fit's (`fit$replicate_averaging$unit_of_sample`).
        unit_of_sample <- fit$replicate_averaging$unit_of_sample
        data_subset <- averageReplicateData(data[, names(unit_of_sample), drop = FALSE], unit_of_sample)
        data_subset[c(fit$replicate_averaging$unit_not_tested_w, fit$replicate_averaging$unit_not_tested_batch), ] <- NA_real_
    } else {
        samples <- rownames(fit$design)
        data_subset <- data[, samples, drop = FALSE]
        if (isTRUE(fit$uses_duplicate_correlation)) {
            # the fit half's block: the same rule on the same design rows
            rows <- design_matrix
            if (sample_id_col %in% colnames(rows)) rownames(rows) <- rows[[sample_id_col]]
            block <- resolveProtTechnicalReplicateBlock(as.data.frame(rows)[samples, , drop = FALSE], group_id, technical_replicate_id)$block
        }
    }
    correlation <- fit$consensus_correlation
    refit <- function(design) {
        if (is.null(block)) return(limma::lmFit(data_subset, design = design))
        limma::lmFit(data_subset, design = design, block = block, correlation = correlation)
    }
    # KIT-331 (VAL-814): with no residual degree of freedom only the fold changes are needed, and the exact standard error
    # has nothing to refit
    \(fit, contrasts) if (daFitHasNoResidualDf(fit)) limma::contrasts.fit(fit, contrasts) else ruvExactContrastsFit(fit, contrasts, fit$design, refit)
}
