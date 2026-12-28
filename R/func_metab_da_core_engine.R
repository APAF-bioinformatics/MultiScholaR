# KIT-076: the fit half of `runTestsContrastsMetabDA`, moved unchanged: the model matrix on every sample, the samples the data
# shares with it, and `lmFit`. It depends on no contrast, so one saved fit serves every contrast of an assay.
#' @param data,design_matrix,formula_string,sample_id_col As `runTestsContrastsMetabDA`.
#' @param group_id,technical_replicate_id The object's declared columns (KIT-128). Without `technical_replicate_id` the
#'   fit is the unblocked `lmFit`, as before. With it the proteomics rule (`resolveProtTechnicalReplicateBlock`) reads the
#'   design rows of the fitted samples: declared technical replicates are fitted with the biological unit as block
#'   (`duplicateCorrelation`, then `lmFit(block, correlation)`; limma User's Guide 11.3 and 9.7), any other design as before.
#' @return The uncontrasted `MArrayLM`; its `design` is the model matrix on the shared samples. With
#'   `technical_replicate_id` it also carries `block_reason`, `uses_duplicate_correlation` and `consensus_correlation`.
#' @noRd
fitMetabDaAssayModel <- function(data, design_matrix, formula_string, sample_id_col = "Run", group_id = NULL,
                                 technical_replicate_id = NULL, ruv_removed_k = 0L) {
    # Prepare design matrix with sample IDs as rownames
    dm <- asOmicsDesignLabels(design_matrix)
    if (sample_id_col %in% colnames(dm)) {
        rownames(dm) <- dm[[sample_id_col]]
    }

    # Create formula and model matrix
    ff <- stats::as.formula(formula_string)
    mod_frame <- stats::model.frame(ff, dm)
    design_m <- stats::model.matrix(ff, mod_frame)
    logger::log_info(sprintf("   design_m dims = %d x %d", nrow(design_m), ncol(design_m)))


    # Subset data to match design matrix samples
    common_samples <- intersect(colnames(data), rownames(design_m))
    if (length(common_samples) == 0) {
        stop("No common samples between data matrix and design matrix")
    }
    data_subset <- data[, common_samples, drop = FALSE]
    design_m <- design_m[common_samples, , drop = FALSE]
    logger::log_info(sprintf("   data_subset dims = %d x %d", nrow(data_subset), ncol(data_subset)))

    logger::log_info("   Running lmFit...")
    # KIT-303 (VAL-499): the legacy route's removed RUV factors leave the residual degrees of freedom (0: unchanged)
    if (is.null(technical_replicate_id)) {
        early <- ruvAdjustFitForRemovedFactors(limma::lmFit(data_subset, design = design_m), ruv_removed_k)
        if (length(early$ruv_not_tested)) logger::log_info(sprintf("   %d features were measured in too few samples to be tested after this and are listed as not tested.", length(early$ruv_not_tested)))
        return(early)
    }
    # KIT-128: the rule proteomics uses, on the design rows of the fitted samples.
    replicate <- resolveProtTechnicalReplicateBlock(as.data.frame(dm)[common_samples, , drop = FALSE], group_id, technical_replicate_id)
    no_replication <- identical(replicate$reason, "spanned_by_design") # KIT-331 (VAL-814): no test, never a refusal
    correlation <- NA_real_
    estimate <- NULL
    decision <- NULL
    averaged <- NULL
    # KIT-331 (VAL-814): with no residual degree of freedom the correlation cannot be estimated; the model is fitted
    # without the block and the DA reports the fold changes only.
    unit_no_df <- isTRUE(replicate$technical) && daUnitsHaveNoResidualDf(design_m, replicate$block)
    if (isTRUE(replicate$technical) && !unit_no_df && nrow(design_m) - qr(design_m)$rank - as.integer(ruv_removed_k %||% 0L) > 0L) {
        estimate <- estimateReplicateCorrelation(data_subset, design_m, replicate$block)
        correlation <- estimate$consensus.correlation
        if (length(correlation) != 1L || !is.finite(correlation)) {
            rlang::abort(sprintf(paste("the correlation between technical replicates of one biological unit could not be",
                "estimated (limma's duplicateCorrelation gave %s), so the model with technical replicates cannot be fitted"),
                paste(format(correlation), collapse = ", ")), class = "omics_da_block_correlation_failed")
        }
        logger::log_info(sprintf("   Technical replicates: %d blocks for %d samples, consensus correlation %.4f",
            replicate$blocks, length(common_samples), correlation))
        # KIT-434 (VAL-998, B1): at or below t the replicates are averaged per biological unit and the unit means are fitted
        # (no block, no correlation); the replicates are never treated as independent samples.
        decision <- resolveReplicateCorrelationDecision(correlation)
        if (isTRUE(decision$average)) {
            averaged <- averageReplicatesPerUnit(data_subset, design_m, replicate$block)
            logger::log_info(sprintf("   Estimated replicate correlation %.4f is at or below %.2f: %d measurements averaged into %d units",
                correlation, decision$threshold, averaged$n_measurements, averaged$n_units))
            fit <- limma::lmFit(averaged$data, design = averaged$design)
            if (nrow(averaged$design) - qr(averaged$design)$rank < 1L) unit_no_df <- TRUE # no unit df: the no-test result (VAL-814)
        } else {
            fit <- limma::lmFit(data_subset, design = design_m, block = replicate$block, correlation = correlation)
        }
    } else {
        fit <- limma::lmFit(data_subset, design = design_m)
    }
    fit$block_reason <- if (is.null(averaged)) replicate$reason else replicateAveragedBlockReason()
    if (unit_no_df || no_replication) fit$da_no_test <- TRUE # KIT-331: no residual df between the units; nothing is tested
    fit$uses_duplicate_correlation <- isTRUE(replicate$technical) && !is.na(correlation) && is.null(averaged)
    fit$consensus_correlation <- correlation
    if (!is.null(decision)) fit$replicate_averaging <- c(replicateAveragingRecord(decision, n_units = if (is.null(averaged)) replicate$blocks else averaged$n_units,
        n_measurements = length(common_samples)), replicateEstimateRecord(estimate),
        list(unit_of_sample = averaged$unit_of_sample))
    adjusted <- ruvAdjustFitForRemovedFactors(fit, ruv_removed_k)
    if (length(adjusted$ruv_not_tested)) logger::log_info(sprintf("   %d features were measured in too few samples to be tested after this and are listed as not tested.", length(adjusted$ruv_not_tested)))
    adjusted
}

# KIT-076: the contrast half of `runTestsContrastsMetabDA`, moved unchanged: the terms checked against the model, then
# `contrasts.fit`, `eBayes`, `treat` when asked, the extraction and the q-values, for one or more contrasts.
#' @param fit The fit half's `MArrayLM`.
#' @param contrast_strings,treat_lfc_cutoff,eBayes_trend,eBayes_robust As `runTestsContrastsMetabDA`.
#' @param contrastsFitFn The contrast step: `limma::contrasts.fit` (today's), or the exact one of the factors-in-the-model
#'   design (`ruvExactContrastsFit`, decision M29).
#' @return `list(results, fit.eb, qvalue_warnings)` for those contrasts, with `features_without_values` (their ids)
#'   when some feature has no value in any fitted sample (KIT-196: not tested, a row without statistics per table).
#' @noRd
applyMetabDaContrasts <- function(fit, contrast_strings, treat_lfc_cutoff = NA, eBayes_trend = TRUE, eBayes_robust = TRUE,
                                  contrastsFitFn = limma::contrasts.fit) {
    design_m <- fit$design


    # =====================================================================
    # VALIDATION: Check that contrast terms exist in design matrix levels
    # This catches the common bug where contrasts are saved without the
    # 'group' prefix (e.g., "Treatment-Control" instead of "groupTreatment-groupControl")
    # =====================================================================
    checked <- omicsSafeContrasts(contrast_strings, colnames(design_m))
    available_levels <- checked$levels
    for (cs in checked$contrasts) {
        # Extract terms from contrast string (split on - or +)
        terms <- unlist(strsplit(cs, "[-+]"))
        terms <- trimws(terms)
        terms <- terms[nzchar(terms)] # Remove empty strings

        missing_terms <- setdiff(terms, available_levels)
        if (length(missing_terms) > 0) {
            error_msg <- sprintf(
                paste0(
                    "Contrast '%s' references undefined levels: [%s].\n",
                    "Available levels from model matrix: [%s].\n\n",
                    "This usually means the contrast was saved with a different formula than currently used.\n",
                    "If using formula '~ 0 + group', contrasts must be in format 'groupX-groupY'.\n",
                    "Check that the design builder formula matches the DA module formula."
                ),
                cs,
                paste(missing_terms, collapse = ", "),
                paste(available_levels, collapse = ", ")
            )
            stop(error_msg)
        }
    }

    # Create contrast matrix
    logger::log_info("   Creating contrast matrix...")
    contr.matrix <- makeOmicsContrasts(contrast_strings, colnames(design_m))

    # Run limma analysis
    logger::log_info("   Running contrasts.fit...")
    cfit <- contrastsFitFn(fit, contrasts = contr.matrix)

    # KIT-196: a feature with no value in any fitted sample has no mean (Amean NaN), so limma's empirical-Bayes step
    # cannot use it (the trend covariate; limma 3.68.4 fitFDistUnequalDF1.R:17). It carries no information and is not
    # tested: it leaves the moderation here and is returned as a row without statistics in every contrast table.
    # KIT-331 (VAL-814): a model with no residual degree of freedom keeps the fold changes and tests nothing.
    no_df <- daFitHasNoResidualDf(fit)
    without_values <- if (no_df) character() else if (!is.null(cfit$Amean)) rownames(cfit$coefficients)[is.na(cfit$Amean)] else character()
    if (!no_df && length(without_values) == nrow(cfit$coefficients)) {
        rlang::abort("no feature has a value in any sample, so nothing can be tested", class = "omics_da_no_observed_features")
    }
    if (length(without_values)) {
        logger::log_info(sprintf("   %d feature(s) with no value in any sample are not tested", length(without_values)))
        cfit <- cfit[!is.na(cfit$Amean), ]
    }

    if (no_df) {
        logger::log_warn("   The model has no residual degree of freedom: fold changes are reported and nothing is tested")
        eb.fit <- daNoTestModeratedFit(cfit)
    } else {
        logger::log_info("   Running eBayes...")
        eb.fit <- limma::eBayes(cfit, trend = eBayes_trend, robust = eBayes_robust)
    }

    # Run treat or standard analysis
    qvalue_failures <- list()

    if (no_df) {
        t.fit <- eb.fit
        treat_layout <- !is.na(treat_lfc_cutoff) && treat_lfc_cutoff > 0
        extract_fn <- function(fit, coef) daNoTestTable(fit, coef, treat = treat_layout)
    } else if (!is.na(treat_lfc_cutoff) && treat_lfc_cutoff > 0) {
        logger::log_info("   Running TREAT analysis with LFC cutoff...")
        # KIT-201 (VAL-127, VAL-131): limma's treat() re-estimates the prior itself (trend and robust FALSE by default);
        # it takes the moderated test's settings, except while a DA made before that change replays.
        moderated <- workflowTreatModerationCurrent()
        t.fit <- limma::treat(eb.fit, lfc = as.double(treat_lfc_cutoff), trend = moderated && isTRUE(eBayes_trend),
            robust = moderated && isTRUE(eBayes_robust))
        extract_fn <- function(fit, coef) limma::topTreat(fit, coef = coef, n = Inf)
    } else {
        logger::log_info("   Running standard analysis...")
        t.fit <- eb.fit
        extract_fn <- function(fit, coef) limma::topTable(fit, coef = coef, number = Inf)
    }

    # Process each contrast
    result_tables <- purrr::map(contrast_strings, function(contrast) {
        logger::log_info(sprintf("      Processing contrast: %s", contrast))
        qvalue_failed <- FALSE

        tryCatch(
            {
                da_tbl <- extract_fn(t.fit, contrast)
                logger::log_info(sprintf("      Extracted %d rows", nrow(da_tbl)))

                # Safe qvalue computation
                valid_p_idx <- which(!is.na(da_tbl$P.Value) & is.finite(da_tbl$P.Value))
                q_values_all <- rep(NA_real_, nrow(da_tbl))
                fdr_values_all <- rep(NA_real_, nrow(da_tbl))

                if (length(valid_p_idx) > 0) {
                    valid_p_values <- da_tbl$P.Value[valid_p_idx]

                    # Edge case checks
                    all_zeros <- all(valid_p_values == 0)
                    all_ones <- all(valid_p_values == 1)
                    too_few <- length(valid_p_values) < 3

                    use_qvalue <- !all_zeros && !all_ones && !too_few

                    if (use_qvalue) {
                        tryCatch(
                            {
                                q_values_all[valid_p_idx] <- qvalue::qvalue(valid_p_values)$qvalues
                                logger::log_info("      qvalue() computation successful")
                            },
                            error = function(e) {
                                qvalue_failed <<- TRUE
                                logger::log_warn(sprintf("      qvalue() failed: %s, using BH", e$message))
                                q_values_all[valid_p_idx] <<- stats::p.adjust(valid_p_values, method = "BH")
                            }
                        )
                    } else {
                        qvalue_failed <- TRUE
                        q_values_all[valid_p_idx] <- stats::p.adjust(valid_p_values, method = "BH")
                        logger::log_info("      Using p.adjust() due to edge case")
                    }

                    # Always compute BH-adjusted FDR
                    fdr_values_all[valid_p_idx] <- stats::p.adjust(valid_p_values, method = "BH")
                }

                # Add columns to results
                da_tbl$fdr_qvalue <- q_values_all
                da_tbl$fdr_value_bh <- fdr_values_all
                da_tbl$raw_pvalue <- da_tbl$P.Value

                if (qvalue_failed) {
                    qvalue_failures[[contrast]] <<- TRUE
                }

                # KIT-196: the features without values, as rows without statistics (AveExpr NA), typed as the table's.
                if (length(without_values)) {
                    untested <- da_tbl[rep(NA_integer_, length(without_values)), , drop = FALSE]
                    rownames(untested) <- without_values
                    da_tbl <- rbind(da_tbl, untested)
                }

                return(da_tbl)
            },
            error = function(e) {
                logger::log_error(sprintf("      ERROR in contrast %s: %s", contrast, e$message))
                stop(e)
            }
        )
    })

    names(result_tables) <- contrast_strings

    result <- list(
        results = result_tables,
        fit.eb = t.fit,
        qvalue_warnings = qvalue_failures
    )
    # KIT-196: present only when some feature had no value in any sample, as `failed_assays` is.
    if (length(without_values)) result$features_without_values <- without_values
    result
}

# ----------------------------------------------------------------------------
# runTestsContrastsMetabDA
# ----------------------------------------------------------------------------
#' Run limma differential abundance analysis for a single assay
#'
#' @description Performs limma-based differential abundance analysis on a
#'   single metabolomics assay matrix. This is the core DA engine adapted from
#'   the proteomics `runTestsContrastsDA()` function. A feature with no value in any sample is not tested and
#'   is listed (`features_without_values`).
#'
#' @param data Numeric matrix with metabolites as rows and samples as columns.
#'   Rownames should be metabolite IDs.
#' @param contrast_strings Character vector of contrast specifications
#'   (e.g., "Treatment-Control").
#' @param design_matrix Data frame containing sample metadata with sample IDs
#'   as a column (will be converted to rownames).
#' @param formula_string Model formula string (e.g., "~ 0 + group").
#' @param sample_id_col Name of the sample ID column in design_matrix.
#' @param treat_lfc_cutoff Optional log fold-change cutoff for TREAT analysis.
#'   Set to NA for standard analysis.
#' @param eBayes_trend Logical, whether to use trend in eBayes.
#' @param eBayes_robust Logical, whether to use robust eBayes.
#' @param group_id,technical_replicate_id Optional names of the design's group column and of the column that names
#'   the biological unit of each run. When given and the design has technical replicates (several runs of one unit,
#'   not spanned by the group), the model is fitted with the unit as block (`limma::duplicateCorrelation`, then
#'   `limma::lmFit(block, correlation)`). `NULL` (the default) fits every run as an independent sample.
#'
#' @return A list containing:
#'   - results: Named list of DE result tables (one per contrast)
#'   - fit.eb: The eBayes fit object
#'   - qvalue_warnings: List of contrasts where qvalue() failed
#'   - features_without_values: present only when the assay held features with no value in any sample; their
#'     ids. Such a feature is not tested: it is a row of every table without statistics (`AveExpr` missing)
#'
#' @importFrom limma lmFit contrasts.fit eBayes treat topTable topTreat makeContrasts
#' @importFrom qvalue qvalue
#' @importFrom stats model.matrix model.frame as.formula p.adjust
#' @importFrom dplyr mutate rename
#' @importFrom rlang ensym as_name
#' @importFrom purrr map
#' @param ruv_removed_k The number of factors the RUV-III-C step removed from the corrected values being tested (the legacy route): the residual degrees of freedom are reduced by it and the variance rescaled before the empirical-Bayes step (KIT-303, VAL-499). `0` (the default) changes nothing.
#' @export
runTestsContrastsMetabDA <- function(
  data,
  contrast_strings,
  design_matrix,
  formula_string,
  sample_id_col = "Run",
  treat_lfc_cutoff = NA,
  eBayes_trend = TRUE,
  eBayes_robust = TRUE,
  group_id = NULL,
  technical_replicate_id = NULL,
  ruv_removed_k = 0L
) {
    logger::log_info("--- Entering runTestsContrastsMetabDA ---")
    logger::log_info(sprintf(
        "   data dims = %d x %d, %d contrasts",
        nrow(data), ncol(data), length(contrast_strings)
    ))
    logger::log_info(sprintf("   contrasts = %s", paste(contrast_strings, collapse = ", ")))

    # KIT-076: the two halves, in the order they ran.
    fit <- fitMetabDaAssayModel(data, design_matrix, formula_string, sample_id_col, group_id, technical_replicate_id,
        ruv_removed_k = ruv_removed_k)
    results <- applyMetabDaContrasts(fit, contrast_strings, treat_lfc_cutoff, eBayes_trend, eBayes_robust)
    logger::log_info("--- Exiting runTestsContrastsMetabDA ---")

    return(results)
}
