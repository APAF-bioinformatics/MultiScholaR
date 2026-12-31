getProtNormFilteringSummaryText <- function(filteringSummaryText) {
  if (!is.null(filteringSummaryText)) {
    return(filteringSummaryText)
  }

  "Filtering summary will be available after normalisation and RUV correction."
}

buildProtNormRuvOptimizationSummary <- function(ruvOptimizationResult, ruvMode, groupingVariable) {
  if (is.null(ruvOptimizationResult)) {
    return("Run normalisation to see RUV optimisation results")
  }
  if (isTRUE(ruvOptimizationResult$ruv_skipped)) return(protNormRuvNotUsedText())
  # S-2, O-1: a run whose controls and k came from a declared rule (a search kept as `sweep_diagnostic`, or no search at all, as
  # on DIA with limpa under a new design) shows what was used, and the search, when there is one, as a labelled block.
  if (ruvMode %in% c("covariates", "correction", "automatic") &&
      (!is.null(ruvOptimizationResult$sweep_diagnostic) || is.null(ruvOptimizationResult$separation_metric_used))) {
    result <- ruvOptimizationResult
    num <- function(x, format) if (length(x) == 1L && !is.na(x)) sprintf(format, x) else "not applicable"
    # F-4: a run can have controls without a recorded share.
    share <- if (length(result$best_percentage) == 1L && is.na(result$best_percentage) &&
        sum(result$best_control_genes_index, na.rm = TRUE) > 0) "not recorded" else num(result$best_percentage, "%.1f%%")
    used <- c("RUV used in this run:", "",
      paste0("* Share of proteins used as controls: ", share),
      paste0("* Number of factors (k): ", num(result$best_k, "%d")),
      paste0("* Control proteins: ", sum(result$best_control_genes_index, na.rm = TRUE)),
      paste0("* RUV grouping variable: ", groupingVariable),
      # F-5: on DIA with limpa the Separation rule's figures are not in the search block below.
      if (is.null(result$sweep_diagnostic) && !is.null(result$k_sweep) && isTRUE(result$ruv_applied) &&
          identical(result$ruv_k_rule, "sweep_bounded")) paste("* The Separation rule set k; its plot is further down on this tab",
            "while the Separation rule is selected."))
    search <- if (!is.null(result$sweep_diagnostic)) c("", "The control search (it set k only under the Separation rule without your own control list; otherwise shown for reference):", "",
      paste0("* Best percentage: ", num(result$sweep_diagnostic$best_percentage, "%.1f%%")),
      paste0("* Best k value: ", num(result$sweep_diagnostic$best_k, "%d")),
      paste0("* Separation score: ", num(result$best_separation_score, "%.4f")),
      paste0("* Composite score: ", num(result$best_composite_score, "%.4f")),
      paste0("* Separation metric: ", result$separation_metric_used %||% "not applicable"),
      paste0("* K penalty weight: ", num(result$k_penalty_weight, "%.1f")),
      paste0("* Adaptive penalty: ", result$adaptive_k_penalty_used %||% FALSE),
      paste0("* Sample size: ", result$sample_size %||% "N/A"))
    return(paste(c(used, search), collapse = "\n"))
  }

  if (ruvMode %in% c("automatic", "covariates", "correction")) { # KIT-041/056: the DIA_LIMPA sweep shares the summary
    return(sprintf(
      paste(
        paste0(if (ruvMode == "covariates") "RUV-III Covariates (negative-control sweep):" else if (ruvMode == "correction") "RUV-III Correction (negative-control sweep):" else "Automatic RUV Optimization Results:", "\n\n* Best percentage: %.1f%%\n* Best k value: %d\n* Separation score: %.4f\n* Composite score: %.4f\n* Control proteins: %d\n* RUV grouping variable: %s\n* Separation metric: %s\n* K penalty weight: %.1f\n* Adaptive penalty: %s\n* Sample size: %s"),
        collapse = ""
      ),
      ruvOptimizationResult$best_percentage,
      ruvOptimizationResult$best_k,
      ifelse(is.null(ruvOptimizationResult$best_separation_score), 0, ruvOptimizationResult$best_separation_score),
      ifelse(is.null(ruvOptimizationResult$best_composite_score), 0, ruvOptimizationResult$best_composite_score),
      sum(ruvOptimizationResult$best_control_genes_index, na.rm = TRUE),
      groupingVariable,
      ruvOptimizationResult$separation_metric_used,
      ifelse(is.null(ruvOptimizationResult$k_penalty_weight), 0, ruvOptimizationResult$k_penalty_weight),
      ifelse(is.null(ruvOptimizationResult$adaptive_k_penalty_used), FALSE, ruvOptimizationResult$adaptive_k_penalty_used),
      ifelse(is.null(ruvOptimizationResult$sample_size), "N/A", ruvOptimizationResult$sample_size)
    ))
  }

  sprintf(
    paste(
      "Manual RUV Parameters:\n\n* Selected percentage: %.1f%%\n* Selected k value: %d\n* Control proteins: %d\n* RUV grouping variable: %s\n* Mode: Manual selection",
      collapse = ""
    ),
    ruvOptimizationResult$best_percentage,
    ruvOptimizationResult$best_k,
    sum(ruvOptimizationResult$best_control_genes_index, na.rm = TRUE),
    groupingVariable
  )
}

#' What the RUV boxes say after the normalisation when no RUV result is held yet.
#' @noRd
protNormRuvNotYetText <- function() paste0("No RUV result yet. If you chose a RUV approach on DIA with limpa, it appears after you press ",
  "'Compute RUV-III Covariates'; with no RUV there is nothing to show.")

#' What the RUV boxes say when the user skipped RUV in this run.
#' @noRd
protNormRuvNotUsedText <- function() "No RUV was used in this run ('No removal of unwanted variation' was selected). Nothing to show here."

#' What the RUV plot and table say for a held result that carries neither (F-2): no control search ran, or, where the
#' Separation rule ran, where its plot is; NULL when the result has a search of its own, or there is no result.
#' @noRd
protNormRuvNoSearchText <- function(ruvOptimizationResult) {
  if (is.null(ruvOptimizationResult) || !is.null(ruvOptimizationResult$optimization_results) ||
      !is.null(ruvOptimizationResult$sweep_diagnostic)) return(NULL)
  if (!is.null(ruvOptimizationResult$k_sweep)) paste0("The Separation rule's plot for this run is\nfurther down on this tab,",
    "\nwhile the Separation rule is selected.") else
    "No control search ran in this run,\nso there is nothing to show here."
}

prepareProtNormOptimizationResultsTable <- function(ruvOptimizationResult) {
  if (isTRUE(ruvOptimizationResult$ruv_skipped)) {
    return(list(hasResults = FALSE, results = data.frame(Message = protNormRuvNotUsedText()), bestPercentage = NULL))
  }
  if (is.null(ruvOptimizationResult) || is.null(ruvOptimizationResult$optimization_results)) {
    return(list(
      hasResults = FALSE,
      results = data.frame(Message = gsub("\n", " ", protNormRuvNoSearchText(ruvOptimizationResult) %||%
        "Run normalisation to see optimisation results", fixed = TRUE)),
      bestPercentage = NULL
    ))
  }

  results_df <- ruvOptimizationResult$optimization_results

  if ("separation_score" %in% colnames(results_df)) {
    results_df$separation_score <- round(results_df$separation_score, 4)
  }
  if ("composite_score" %in% colnames(results_df)) {
    results_df$composite_score <- round(results_df$composite_score, 4)
  }

  list(
    hasResults = TRUE,
    results = results_df,
    bestPercentage = ruvOptimizationResult$best_percentage
  )
}

resolveProtNormFinalQcRenderState <- function(finalQcPlot, finalFilteringPlot) {
  if (!is.null(finalQcPlot) && !is.null(finalFilteringPlot)) {
    return(list(
      mode = "combined",
      finalQcPlot = finalQcPlot,
      finalFilteringPlot = finalFilteringPlot
    ))
  }

  if (!is.null(finalFilteringPlot)) {
    return(list(
      mode = "filtering_only",
      finalFilteringPlot = finalFilteringPlot
    ))
  }

  if (!is.null(finalQcPlot)) {
    return(list(
      mode = "pca_only",
      finalQcPlot = finalQcPlot
    ))
  }

  list(mode = "placeholder")
}

getProtNormRuvCanonicalCorrelationPlot <- function(ruvOptimizationResult) {
  if (!is.null(ruvOptimizationResult) && !is.null(ruvOptimizationResult$best_cancor_plot)) {
    return(ruvOptimizationResult$best_cancor_plot)
  }

  NULL
}

getProtNormDefaultCorrelationFilterSummaryText <- function() {
  "No correlation filtering applied yet"
}

getProtNormRuvGroupingVariable <- function(ruvGroupingVariable) {
  if (is.null(ruvGroupingVariable) || ruvGroupingVariable == "") {
    return("group")
  }

  ruvGroupingVariable
}

shouldProtNormAutoGeneratePreQc <- function(selectedTabValue, currentState, preNormQcGenerated) {
  valid_states_for_norm_tab <- c("protein_replicate_filtered", "normalized", "ruv_corrected", "correlation_filtered")

  !is.null(selectedTabValue) &&
    selectedTabValue == "normalization" &&
    currentState %in% valid_states_for_norm_tab &&
    !preNormQcGenerated
}

regenerateProtNormQcForAestheticChange <- function(
  normData,
  generatePreNormalizationQcFn,
  generatePostNormalizationQcFn,
  generateRuvCorrectedQcFn,
  messageFn = message,
  dispatchFiguresFn = NULL
) {
  # KIT-122: on a managed session the worker saves each existing stage's figures under the new aesthetics first, and
  # the regeneration below runs in its delivery (this function again, without the dispatcher).
  if (is.function(dispatchFiguresFn)) {
    post <- isTRUE(normData$normalization_complete) && !is.null(normData$normalized_protein_obj)
    ruv <- isTRUE(normData$ruv_complete) && !is.null(normData$ruv_normalized_obj)
    if (!isTRUE(normData$pre_norm_qc_generated) && !post && !ruv) return(invisible(NULL))
    dispatched <- dispatchFiguresFn(
      sources = function(manager) c(
        if (isTRUE(normData$pre_norm_qc_generated)) list(resolveProtNormQcStateObject(manager, messageFn = messageFn)$currentS4),
        if (isTRUE(normData$normalization_complete)) list(normData$normalized_protein_obj),
        if (isTRUE(normData$ruv_complete)) list(normData$ruv_normalized_obj)),
      then = function() regenerateProtNormQcForAestheticChange(normData, generatePreNormalizationQcFn,
        generatePostNormalizationQcFn, generateRuvCorrectedQcFn, messageFn),
      failed = function(e) messageFn(paste("Error regenerating the QC figures:", conditionMessage(e))))
    if (!isFALSE(dispatched)) return(invisible(NULL))
  }
  withDIAStateScope(getDIAActiveManager(), function() {
  if (normData$pre_norm_qc_generated) {
    messageFn("Regenerating pre-normalization QC plots with new aesthetics...")
    tryCatch({
      generatePreNormalizationQcFn()
    }, error = function(e) {
      messageFn(paste("Error regenerating pre-normalization QC:", e$message))
    })
  }

  if (normData$normalization_complete && !is.null(normData$normalized_protein_obj)) {
    messageFn("Regenerating post-normalization QC plots with new aesthetics...")
    tryCatch({
      generatePostNormalizationQcFn(getDIAOwnedInput(normData, "normalized_protein_obj"))
    }, error = function(e) {
      messageFn(paste("Error regenerating post-normalization QC:", e$message))
    })
  }

  if (normData$ruv_complete && !is.null(normData$ruv_normalized_obj)) {
    messageFn("Regenerating RUV-corrected QC plots with new aesthetics...")
    tryCatch({
      generateRuvCorrectedQcFn(getDIAOwnedInput(normData, "ruv_normalized_obj"))
    }, error = function(e) {
      messageFn(paste("Error regenerating RUV-corrected QC:", e$message))
    })
  }

  invisible(NULL)
  })
}

initializeProtNormQcPlotPaths <- function(qcPlotPaths = NULL) {
  if (!is.null(qcPlotPaths)) {
    return(qcPlotPaths)
  }

  list(
    post_filtering = list(),
    post_normalization = list(),
    ruv_corrected = list()
  )
}

recordProtNormQcPlotPath <- function(qcPlotPaths, stage, plotType, path) {
  qcPlotPaths <- initializeProtNormQcPlotPaths(qcPlotPaths)

  if (!is.null(path)) {
    qcPlotPaths[[stage]][[plotType]] <- path
  }

  qcPlotPaths
}

#' G3-18: the Post-Normalisation QC text after RUV, with the two real protein numbers.
#' @param before,after Proteins before and after the step. @param method,mode,k,percentage The run's RUV settings.
#' @return One string.
#' @noRd
protNormRuvFilteringText <- function(before, after, method, mode, k, percentage) {
  # no share of negative controls is recorded for supplied or all-protein controls: its line is left out
  share <- if (length(percentage) == 1L && !is.na(percentage)) sprintf("\n* Negative control %%: %.1f", as.numeric(percentage)) else ""
  sprintf(paste0("Filtering Summary through Normalisation & RUV:\n\n* Proteins before RUV: %d\n* Proteins after RUV: %d\n",
    "* Proteins removed in this step: %d\n\nRUV Parameters:\n* Normalisation method: %s\n* RUV mode: %s\n",
    "* RUV k value: %d%s"), as.integer(before), as.integer(after), as.integer(before - after),
    method, mode, as.integer(k), share)
}

#' G3-18: the same text where the step removes nothing (no RUV, or DIA with limpa).
#' @param count Proteins going on, or NULL when not known.
#' @return One string.
#' @noRd
protNormNoRemovalText <- function(count = NULL) {
  paste(c("No proteins were removed in this step.",
    if (length(count) == 1L && !is.na(count)) sprintf("Proteins going on to the differential analysis: %d.", as.integer(count))),
    collapse = " ")
}

#' The protein rows of a saved protein state, or NULL when they cannot be read.
#' @noRd
protNormSavedProteinRows <- function(manager, reference) {
  tryCatch(readDIAStateMetadata(manager, reference)$data$components$protein_quant_table$metadata$shape[[1L]],
    error = function(e) NULL)
}
