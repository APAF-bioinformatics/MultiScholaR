updateProtNormFinalFilteringPlot <- function(
  finalS4ForDe,
  normData,
  omicType,
  experimentLabel,
  updateProteinFilteringFn = updateProteinFiltering,
  messagePrefix = "*** CORRELATION STEP 3",
  messageFn = message
) {
  final_filtering_plot <- tryCatch({
    messageFn("   [mod_prot_norm] Calling updateProteinFiltering...")
    result <- updateProteinFilteringFn(
      data = finalS4ForDe,
      step_name = "12_correlation_filtered",
      omic_type = omicType,
      experiment_label = experimentLabel,
      return_grid = TRUE,
      overwrite = TRUE
    )
    messageFn("   [mod_prot_norm] updateProteinFiltering returned.")
    result
  }, error = function(e) {
    messageFn(paste("*** WARNING: updateProteinFiltering failed:", e$message, "***"))
    messageFn(sprintf("%s: Continuing without filtering plot update ***", messagePrefix))
    NULL
  })

  normData$final_filtering_plot <- final_filtering_plot

  invisible(final_filtering_plot)
}

updateProtNormFinalQcPlot <- function(
  finalS4ForDe,
  normData,
  title,
  getPlotAestheticsFn,
  plotPcaFn = plotPca,
  messageFn = message
) {
  tryCatch({
    aesthetics <- getPlotAestheticsFn()
    normData$final_qc_plot <- plotPcaFn(
      finalS4ForDe,
      grouping_variable = aesthetics$color_var,
      label_column = "",
      shape_variable = aesthetics$shape_var,
      title = title,
      font_size = 8
    )
  }, error = function(e) {
    messageFn(paste("Error generating final QC plot:", e$message))
  })

  invisible(normData$final_qc_plot)
}

finalizeProtNormCorrelationWorkflowState <- function(
  finalS4ForDe,
  workflowData,
  correlationThreshold = NULL,
  skipped = FALSE,
  timeFn = Sys.time,
  messagePrefix = "*** CORRELATION",
  messageFn = message,
  catFn = cat
) {
  manager <- workflowData$state_manager
  checkpoint <- readDIAStateMetadata(manager, finalS4ForDe)$data
  config <- if (skipped) list(min_pearson_correlation_threshold = 0, skipped = TRUE) else
    list(min_pearson_correlation_threshold = correlationThreshold)
  accepted <- if (manager$current_state == "correlation_filtered") readDIAStateMetadata(manager) else NULL
  if (is.null(accepted) || !identical(accepted$data$components, checkpoint$components) ||
      !identical(accepted$config, config)) {
    commitDIAReferenceState(manager, "correlation_filtered", checkpoint, config,
      if (skipped) "Skipped final sample correlation filter" else "Applied final sample correlation filter (chunk 28)")
  }
  noteProtCorrelationFigure(manager)
  workflowData$ruv_normalised_for_da_analysis_obj <- getDIAStateReference(manager)
  workflowData$state_update_trigger <- timeFn()
  status <- workflowData$tab_status
  # KIT-306 (VAL-498): while a RUV covariates request stands failed (DIA with limpa), this step does not complete the tab.
  failed <- protNormRuvFailed(workflowData)
  # G3-19: nor while the chosen RUV-III step is still to be run.
  status$normalization <- if (failed || protNormRuvPendingForDa(workflowData)) "pending" else "complete"
  status$differential_expression <- if (failed) "disabled" else "pending"
  workflowData$tab_status <- status
  workflowData$protein_counts$final_for_de <- checkpoint$metadata$proteins
  return(list(finalProteinCount = checkpoint$metadata$proteins,
    finalSampleCount = length(setdiff(checkpoint$dimensions$columns, checkpoint$slots$protein_id_column))))
}

buildProtNormCorrelationSummaryText <- function(
  finalProteinCount,
  finalSampleCount,
  correlationThreshold = NULL,
  skipped = FALSE
) {
  if (skipped) {
    return(sprintf(
      paste(
        "Correlation filtering SKIPPED.",
        "",
        "All samples retained.",
        "Proteins remaining: %d",
        "Samples remaining: %d",
        "",
        "Ready for differential abundance analysis.",
        sep = "\n"
      ),
      finalProteinCount,
      finalSampleCount
    ))
  }

  sprintf(
    paste(
      "Correlation filtering completed successfully!",
      "",
      "Threshold: %.2f",
      "Proteins remaining: %d",
      "Samples remaining: %d",
      "",
      "Ready for differential abundance analysis.",
      sep = "\n"
    ),
    correlationThreshold,
    finalProteinCount,
    finalSampleCount
  )
}

resolveProtNormCorrelationInputObject <- function(
  ruvNormalizedObj,
  startMessage,
  missingObjectMessage,
  messageFn = message
) {
  if (is.null(ruvNormalizedObj)) {
    stop(missingObjectMessage)
  }

  messageFn(sprintf("--- DEBUG66 [mod_prot_norm]: %s ---", startMessage))
  messageFn(sprintf(
    "   [mod_prot_norm] Input Object (ruv_s4) Dimensions: %d proteins x %d samples",
    nrow(ruvNormalizedObj@protein_quant_table),
    ncol(ruvNormalizedObj@protein_quant_table) - 1
  ))

  ruvNormalizedObj
}

runProtNormCorrelationVectorStep <- function(
  ruvS4,
  correlationThreshold,
  normData,
  getRuvGroupingVariableFn,
  pearsonCorForSamplePairsFn = pearsonCorForSamplePairs,
  timeFn = Sys.time,
  messageFn = message
) {
  messageFn("*** CORRELATION STEP 1: Calculating sample correlations ***")
  messageFn("   [mod_prot_norm] Calling pearsonCorForSamplePairs...")

  start_time_step1 <- timeFn()
  correlation_vec <- pearsonCorForSamplePairsFn(
    ruvS4,
    tech_rep_remove_regex = "pool",
    correlation_group = getRuvGroupingVariableFn()
  )
  end_time_step1 <- timeFn()

  messageFn(sprintf(
    "   [mod_prot_norm] pearsonCorForSamplePairs returned. Duration: %.2f secs",
    as.numeric(difftime(end_time_step1, start_time_step1, units = "secs"))
  ))
  messageFn(sprintf("   [mod_prot_norm] Correlation Vector Size: %d rows", nrow(correlation_vec)))

  normData$correlation_vector <- correlation_vec
  normData$correlation_threshold <- correlationThreshold
  messageFn("*** CORRELATION STEP 1: Sample correlations calculated ***")

  correlation_vec
}

runProtNormCorrelationFilterStep <- function(
  ruvS4,
  correlationVec,
  correlationThreshold,
  normData,
  filterSamplesFn = filterSamplesByProteinCorrelationThreshold,
  gcFn = gc,
  timeFn = Sys.time,
  messageFn = message
) {
  messageFn("*** CORRELATION STEP 2: Applying correlation threshold filter ***")
  messageFn("   [mod_prot_norm] Calling filterSamplesByProteinCorrelationThreshold...")

  start_time_step2 <- timeFn()
  final_s4_for_de <- filterSamplesFn(
    ruvS4,
    pearson_correlation_per_pair = correlationVec,
    min_pearson_correlation_threshold = correlationThreshold
  )
  end_time_step2 <- timeFn()

  messageFn(sprintf(
    "   [mod_prot_norm] filterSamplesByProteinCorrelationThreshold returned. Duration: %.2f secs",
    as.numeric(difftime(end_time_step2, start_time_step2, units = "secs"))
  ))

  normData <- setDIAOwnedPayload(normData, "correlation_filtered_obj", final_s4_for_de)
  normData$correlation_skipped <- FALSE
  messageFn("*** CORRELATION STEP 2: Correlation filtering applied ***")
  messageFn("*** CORRELATION STEP 2: Running garbage collection ***")
  gcFn()

  final_s4_for_de
}

prepareProtNormSkippedCorrelationState <- function(
  ruvS4,
  normData,
  gcFn = gc,
  messageFn = message
) {
  messageFn("*** SKIP CORRELATION: Bypassing sample filtering ***")

  normData$correlation_vector <- NULL
  normData$correlation_threshold <- NULL
  normData$correlation_skipped <- TRUE
  normData <- setDIAOwnedPayload(normData, "correlation_filtered_obj", ruvS4)

  messageFn("*** SKIP CORRELATION: Object passed through without filtering ***")
  gcFn()

  ruvS4
}

runProtNormApplyCorrelationWorkflow <- function(
  ruvS4,
  correlationThreshold,
  normData,
  experimentPaths,
  workflowData,
  omicType,
  experimentLabel,
  getRuvGroupingVariableFn,
  getPlotAestheticsFn,
  runVectorStepFn = runProtNormCorrelationVectorStep,
  runFilterStepFn = runProtNormCorrelationFilterStep,
  updateFinalFilteringPlotFn = updateProtNormFinalFilteringPlot,
  updateFinalQcPlotFn = updateProtNormFinalQcPlot,
  saveCorrelationResultsFn = saveProtNormCorrelationResults,
  withProgressFn = shiny::withProgress,
  incProgressFn = shiny::incProgress,
  gcFn = gc,
  messageFn = message
) {
  withProgressFn(message = "Applying correlation filter...", value = 0, {
    incProgressFn(0.3, detail = "Calculating sample correlations...")
    correlation_vec <- runVectorStepFn(
      ruvS4 = ruvS4,
      correlationThreshold = correlationThreshold,
      normData = normData,
      getRuvGroupingVariableFn = getRuvGroupingVariableFn,
      messageFn = messageFn
    )

    incProgressFn(0.4, detail = "Filtering low-correlation samples...")
    final_s4_for_de <- runFilterStepFn(
      ruvS4 = ruvS4,
      correlationVec = correlation_vec,
      correlationThreshold = correlationThreshold,
      normData = normData,
      messageFn = messageFn
    )

    incProgressFn(0.2, detail = "Updating tracking...")
    messageFn("*** CORRELATION STEP 3: Updating protein filtering tracking ***")

    updateFinalFilteringPlotFn(
      finalS4ForDe = final_s4_for_de,
      normData = normData,
      omicType = omicType,
      experimentLabel = experimentLabel,
      messagePrefix = "*** CORRELATION STEP 3",
      messageFn = messageFn
    )

    updateFinalQcPlotFn(
      finalS4ForDe = final_s4_for_de,
      normData = normData,
      title = "Final Correlation-Filtered Data",
      getPlotAestheticsFn = getPlotAestheticsFn,
      messageFn = messageFn
    )

    incProgressFn(0.1, detail = "Saving results...")
    messageFn("*** CORRELATION STEP 4: Saving final results ***")
    messageFn("*** CORRELATION STEP 4: Running garbage collection before saves ***")
    gcFn()

    tryCatch({
      saveCorrelationResultsFn(
        finalS4ForDe = final_s4_for_de,
        experimentPaths = experimentPaths,
        normRuvOptimizationResult = normData$ruv_optimization_result,
        workflowRuvOptimizationResult = workflowData$ruv_optimization_result,
        messagePrefix = "*** CORRELATION STEP 4",
        messageFn = messageFn
      )
    }, error = function(e) {
      messageFn(paste("Warning: Could not save files:", e$message))
    })

    final_s4_for_de
  })
}

runProtNormSkipCorrelationWorkflow <- function(
  ruvS4,
  normData,
  experimentPaths,
  workflowData,
  omicType,
  experimentLabel,
  getPlotAestheticsFn,
  prepareSkippedStateFn = prepareProtNormSkippedCorrelationState,
  updateFinalFilteringPlotFn = updateProtNormFinalFilteringPlot,
  updateFinalQcPlotFn = updateProtNormFinalQcPlot,
  saveCorrelationResultsFn = saveProtNormCorrelationResults,
  withProgressFn = shiny::withProgress,
  incProgressFn = shiny::incProgress,
  gcFn = gc,
  messageFn = message
) {
  withProgressFn(message = "Skipping filter and saving...", value = 0, {
    incProgressFn(0.3, detail = "Bypassing filter...")
    final_s4_for_de <- prepareSkippedStateFn(
      ruvS4 = ruvS4,
      normData = normData,
      gcFn = gcFn,
      messageFn = messageFn
    )

    incProgressFn(0.2, detail = "Updating tracking...")
    messageFn("*** SKIP CORRELATION: Updating protein filtering tracking ***")

    updateFinalFilteringPlotFn(
      finalS4ForDe = final_s4_for_de,
      normData = normData,
      omicType = omicType,
      experimentLabel = experimentLabel,
      messagePrefix = "*** SKIP CORRELATION",
      messageFn = messageFn
    )

    updateFinalQcPlotFn(
      finalS4ForDe = final_s4_for_de,
      normData = normData,
      title = "Final Data (Correlation Filter Skipped)",
      getPlotAestheticsFn = getPlotAestheticsFn,
      messageFn = messageFn
    )

    incProgressFn(0.2, detail = "Saving results...")
    messageFn("*** SKIP CORRELATION: Saving final results ***")
    gcFn()

    tryCatch({
      saveCorrelationResultsFn(
        finalS4ForDe = final_s4_for_de,
        experimentPaths = experimentPaths,
        normRuvOptimizationResult = normData$ruv_optimization_result,
        workflowRuvOptimizationResult = workflowData$ruv_optimization_result,
        messagePrefix = "*** SKIP CORRELATION",
        messageFn = messageFn
      )
    }, error = function(e) {
      messageFn(paste("Warning: Could not save files:", e$message))
    })

    final_s4_for_de
  })
}

completeProtNormCorrelationWorkflow <- function(
  finalS4ForDe,
  workflowData,
  output,
  normData,
  correlationThreshold = NULL,
  skipped = FALSE,
  successNotification,
  completionMessage,
  messagePrefix,
  showNotificationFn = shiny::showNotification,
  renderTextFn = shiny::renderText,
  messageFn = message,
  ruvRemoved = FALSE
) {
  status_before <- shiny::isolate(workflowData$tab_status)
  correlation_metrics <- finalizeProtNormCorrelationWorkflowState(
    finalS4ForDe = finalS4ForDe,
    workflowData = workflowData,
    correlationThreshold = correlationThreshold,
    skipped = skipped,
    messagePrefix = messagePrefix,
    messageFn = messageFn
  )

  correlation_summary <- buildProtNormCorrelationSummaryText(
    finalProteinCount = correlation_metrics$finalProteinCount,
    finalSampleCount = correlation_metrics$finalSampleCount,
    correlationThreshold = correlationThreshold,
    skipped = skipped
  )
  ready_summary <- correlation_summary
  # KIT-306 (VAL-498): the "Ready" sentence and notice are replaced while a RUV covariates request stands failed.
  ruvFailed <- protNormRuvFailed(workflowData)
  if (ruvFailed) {
    correlation_summary <- sub("Ready for differential abundance analysis.", protNormRuvFailedTexts()$correlation,
      correlation_summary, fixed = TRUE)
    successNotification <- protNormRuvFailedTexts()$correlation
  }
  # A3: on DIA with limpa, while the chosen RUV step is still to be done, the step says so instead of "Ready".
  nextStep <- if (!ruvFailed) protNormRuvNextStepText(workflowData)
  if (!is.null(nextStep)) {
    correlation_summary <- sub("Ready for differential abundance analysis.", nextStep, correlation_summary, fixed = TRUE)
    successNotification <- sub("Ready for differential abundance analysis.", nextStep, successNotification, fixed = TRUE)
  }
  output$correlation_filter_summary <- renderTextFn(correlation_summary)
  output$correlation_removed_samples <- omicsCorrelationRemovedOutput(
    if (!skipped) shiny::isolate(normData$correlation_removal))
  # Kept for the RUV-III step, which ends what the summary says is still to be done.
  if (!identical(correlation_summary, ready_summary)) normData$correlation_summary_ready <- ready_summary else
    if (!is.null(normData$correlation_summary_ready)) normData$correlation_summary_ready <- NULL

  # KIT-276 (P02, P05): the filter applied after a RUV step (`ruvRemoved`, read from the head before the filter ran) leaves
  # the table without the RUV result, so the tab's RUV holders and summary say so (drafts, VAL-41). The first filter, or one
  # after no RUV step, leaves them alone.
  if (isTRUE(ruvRemoved)) {
    clearProtNormRuvHolders(normData, workflowData)
    output$ruv_covariates_summary <- renderTextFn(protNormRuvSkipTexts()$reapplied)
  }

  normData$correlation_filtering_complete <- TRUE

  showNotificationFn(
    successNotification,
    type = if (ruvFailed) "warning" else "message",
    duration = if (ruvFailed) 10 else 5
  )

  messageFn(completionMessage)
  settleNormReplacedSteps(workflowData, status_before, "proteomics")

  invisible(correlation_metrics)
}

handleProtNormCorrelationError <- function(
  error,
  logPrefix,
  notificationPrefix,
  showNotificationFn = shiny::showNotification,
  messageFn = message
) {
  messageFn(paste(logPrefix, error$message))
  showNotificationFn(
    paste(notificationPrefix, cli::ansi_strip(conditionMessage(error))),
    type = "error",
    duration = if (omicsCorrelationRefused(error)) 30 else 10
  )

  invisible(NULL)
}
