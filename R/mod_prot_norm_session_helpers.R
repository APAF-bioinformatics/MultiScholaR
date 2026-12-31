canProtNormExportFilteredSession <- function(
  correlationFilteringComplete,
  correlationFilteredObj
) {
  isTRUE(correlationFilteringComplete) && !is.null(correlationFilteredObj)
}

#' What an export button says when it is pressed before the correlation filter step (or again after a new
#' normalisation run, which removes the filter's table).
#' @return A string.
#' @noRd
protNormCorrelationStepText <- function() {
  paste("Press 'Apply Correlation Filter' or 'Skip the correlation filter (keep all samples)' on the Normalisation",
    "tab first, then export.")
}

#' The refusal of a session export whose current table is not the normalisation tab's last result (KIT-206, VAL-134
#' (1); parity with VAL-105 (2)): "Export Filtered Data Session", the Summary's archive refresh and the S4
#' compatibility download. The head passes when it is the result itself, or when its table's components are the
#' result's (the correlation commit and the DA re-commit keep them); a result-class head (`enrichment_completed`) is
#' judged by the table it was made from; on DIA_LIMPA the RUV covariates' states pass on their own correlation result
#' (a reopened project's `correlation_filtered_obj` names the correlation state); an unreadable record passes, as
#' KIT-182's correlation guard does. Recorded divergence: plain words for non-specialists, not conventions/R.md's
#' "state the offending value" (as KIT-182 and KIT-194).
#' @param manager The session's owner; NULL or an owner without reference states passes.
#' @param result The tab's last result (`correlation_filtered_obj`), or the earlier export's correlation reference.
#' @return TRUE invisibly, or an error of class `prot_norm_correlation_input_stale`.
#' @noRd
assertProtNormExportHeadCurrent <- function(manager, result) {
  if (is.null(manager) || !inherits(manager, "DIAStateAdapter") || !usesDIAReferenceStates(manager)) {
    return(invisible(TRUE))
  }
  # The owned-payload form of the tab's state carries no lineage record.
  if (!isSavedWorkflowReference(result)) return(invisible(TRUE))
  withDIAStateScope(manager, function() {
    head <- getDIAStateReference(manager)
    if (identical(head$entity_id, result$entity_id)) return(invisible(TRUE))
    judged <- manager$current_state
    head_spec <- readDIALineageRecord(manager, head)
    if (is.null(head_spec)) return(invisible(TRUE))
    if (!isTRUE(head_spec$class %in% c("ProteinQuantitativeData", "PeptideQuantitativeData"))) {
      # A result (enrichment_completed): the table it was made from is judged.
      judged <- tryCatch(readComponentMetadata(manager, head)$previous_state,
        saved_entity_unsupported = function(e) NULL, saved_entity_corrupt = function(e) NULL)
      # A result committed again on itself (a second enrichment run) names itself as its previous state; the table
      # it was made from is then the state before it in the active history (KIT-206 audit I01).
      if (identical(judged, manager$current_state)) {
        history <- diaStateHistory(manager)
        position <- match(judged, history)
        judged <- if (!is.na(position) && position > 1L) history[[position - 1L]] else NULL
      }
      if (!is.character(judged) || length(judged) != 1L || is.na(judged)) return(invisible(TRUE))
      head <- getDIAStateReference(manager, judged)
      if (is.null(head) || identical(head$entity_id, result$entity_id)) return(invisible(TRUE))
      head_spec <- readDIALineageRecord(manager, head)
      if (is.null(head_spec)) return(invisible(TRUE))
    }
    if (identical(manager$workflow_type, "DIA_LIMPA") && isTRUE(judged %in% c("ruv_covariates", "ruv_corrected")) &&
      "correlation_filtered" %in% diaStateHistory(manager)) {
      return(invisible(TRUE))
    }
    result_spec <- readDIALineageRecord(manager, result)
    if (is.null(result_spec) || identical(head_spec$components, result_spec$components)) return(invisible(TRUE))
    rlang::abort(paste0("the current table is not the normalisation tab's last result (from the correlation filter, ",
      "its Skip, or on DIA with limpa the RUV covariates step): a step was applied or reverted since that result was ",
      "made, so the exported session would not describe the current table. Press \"Run Normalisation & RUV\" again, ",
      "apply or skip the correlation filter (on DIA with limpa, then the RUV covariates step), then export."),
      class = "prot_norm_correlation_input_stale")
  })
}

#' The normalisation tab's session export as the Summary's copy uses it: the export button's own refusals and workflow,
#' without its messages.
#' @return The export workflow's value; an error that says why when the button would refuse.
#' @noRd
protNormExportSessionForCopy <- function(input, workflowData, normData, experimentPaths) {
  withDIAStateScope(workflowData$state_manager, function() {
    if (!canProtNormExportFilteredSession(normData$correlation_filtering_complete,
      getDIAOwnedInput(normData, "correlation_filtered_obj"))) {
      rlang::abort(protNormCorrelationStepText(), class = "prot_norm_export_too_early")
    }
    if (protNormRuvFailed(workflowData)) rlang::abort(protNormRuvFailedTexts()$export)
    assertProtNormExportHeadCurrent(workflowData$state_manager, normData$correlation_filtered_obj)
    runProtNormExportSessionWorkflow(workflowData = workflowData, normData = normData, input = input,
      sourceDir = resolveProtNormExportSourceDir(experimentPaths))
  })
}

resolveProtNormExportSourceDir <- function(
  experimentPaths,
  dirExistsFn = dir.exists
) {
  source_dir <- experimentPaths$source_dir
  if (is.null(source_dir) || !dirExistsFn(source_dir)) {
    stop("Could not find the source directory to save session data.")
  }

  source_dir
}

collectProtNormExportSessionData <- function(
  workflowData,
  normData,
  input,
  timeFn = Sys.time,
  messageFn = message
) {
  current_state_name <- workflowData$state_manager$current_state
  current_s4_object <- readDIAStateObject(workflowData$state_manager, current_state_name)
  r6_complete_states <- tryCatch(
    if (inherits(workflowData$state_manager, "DIAStateAdapter")) {
      materializeDIAStates(workflowData$state_manager$.context, share_immutable = TRUE)
    } else workflowData$state_manager$states,
    error = function(e) NULL
  )
  if (is.null(r6_complete_states)) {
    r6_complete_states <- list()
  }
  r6_state_history <- tryCatch(
    workflowData$state_manager$state_history,
    error = function(e) NULL
  )
  if (is.null(r6_state_history)) {
    r6_state_history <- current_state_name
  }

  workflow_type <- if (!is.null(workflowData$config_list) &&
    !is.null(workflowData$config_list$globalParameters) &&
    !is.null(workflowData$config_list$globalParameters$workflow_type)) {
    workflowData$config_list$globalParameters$workflow_type
  } else if (!is.null(current_s4_object@args$globalParameters$workflow_type)) {
    current_s4_object@args$globalParameters$workflow_type
  } else {
    "DIA"
  }

  current_args <- tryCatch(current_s4_object@args, error = function(e) list())
  current_global_params <- if (!is.null(current_args$globalParameters)) {
    current_args$globalParameters
  } else {
    list()
  }
  config_global_params <- if (!is.null(workflowData$config_list) &&
    !is.null(workflowData$config_list$globalParameters)) {
    workflowData$config_list$globalParameters
  } else {
    list()
  }
  report_template <- config_global_params$report_template
  if (is.null(report_template) || !nzchar(report_template)) {
    report_template <- current_global_params$report_template
  }
  limpa_dpc_quant_results <- current_args$limpa_dpc_quant_results
  # KIT-046: the limpa summary follows the workflow type; a limpa configuration section or argument on a DIA
  # object does not flip the route. The DPC parameters are recorded on the head by KIT-047, not read from args here.
  limpa_parameters <- NULL
  limpa_applied <- identical(workflow_type, "DIA_LIMPA")

  session_data <- list(
    r6_current_state_name = current_state_name,
    r6_complete_states = r6_complete_states,
    r6_state_history = r6_state_history,
    current_s4_object = current_s4_object,
    correlation_filtered_s4 = getDIAOwnedPayload(normData, "correlation_filtered_obj"),
    contrasts_tbl = workflowData$contrasts_tbl,
    design_matrix = workflowData$design_matrix,
    config_list = workflowData$config_list,
    export_timestamp = timeFn(),
    normalization_method = input$norm_method,
    ruv_mode = input$ruv_mode,
    ruv_applied = (input$ruv_mode != "skip"),
    ruv_k = normData$best_k,
    correlation_threshold = normData$correlation_threshold,
    workflow_type = workflow_type,
    report_template = report_template,
    use_limpa = limpa_applied,
    limpa_applied = limpa_applied,
    limpa_parameters = limpa_parameters,
    limpa_dpc_quant_results = limpa_dpc_quant_results,
    fasta_metadata = workflowData$fasta_metadata,
    accession_cleanup_results = workflowData$accession_cleanup_results,
    ruv_optimization_result = workflowData$ruv_optimization_result,
    qc_params = workflowData$qc_params,
    protein_counts = workflowData$protein_counts,
    mixed_species_analysis = workflowData$mixed_species_analysis,
    final_protein_count = length(unique(
      current_s4_object@protein_quant_table[[current_s4_object@protein_id_column]]
    )),
    final_sample_count = length(setdiff(
      colnames(current_s4_object@protein_quant_table),
      current_s4_object@protein_id_column
    ))
  )
  # Which imported sample each saved name is; absent for a design with no record.
  session_data$design_renames <- workflowData$design_renames
  # The project's files did not hold this design when it was exported (added only then): a load says so.
  if (omicsDesignFilesAreBehind(workflowData$state_manager)) session_data$design_files_behind <- TRUE
  # A skipped correlation filter (added only then): the summary says so.
  if (workflowCorrelationWasSkipped(workflowData$state_manager, "correlation_filtered")) session_data$correlation_skipped <- TRUE
  # The method of the last differential analysis, under a name of its own: `da_ui_params` would mark the file as one
  # rewritten from the Summary tab (`reopenedProtDaFormula`).
  session_data$da_significance_method <- workflowData$da_ui_params$significance_method
  # What a load of this file gives back; only what there is.
  for (field in c("organism_name", "taxon_id", "column_mapping", "ruv_control_list")) {
    if (length(workflowData[[field]])) session_data[[field]] <- workflowData[[field]]
  }

  messageFn("*** EXPORT: Gathered session data successfully ***")
  messageFn(sprintf("*** EXPORT: Final protein count: %d ***", session_data$final_protein_count))
  messageFn(sprintf("*** EXPORT: Final sample count: %d ***", session_data$final_sample_count))
  messageFn(sprintf(
    "*** EXPORT: Contrasts available: %d ***",
    ifelse(is.null(session_data$contrasts_tbl), 0, nrow(session_data$contrasts_tbl))
  ))

  session_data
}

saveProtNormExportArtifacts <- function(
  sessionData,
  sourceDir,
  timeFn = Sys.time,
  formatTimeFn = format,
  saveRdsFn = saveRDS,
  writeLinesFn = writeLines,
  fileExistsFn = file.exists,
  messageFn = message,
  publicationRequest = NULL
) {
  timestamp_str <- if (is.null(publicationRequest)) formatTimeFn(timeFn(), "%Y%m%d_%H%M%S") else
    publicationRequest$timestamp
  session_filename <- sprintf("filtered_session_data_%s.rds", timestamp_str)
  session_filepath <- file.path(sourceDir, session_filename)

  latest_filename <- "filtered_session_data_latest.rds"
  latest_filepath <- file.path(sourceDir, latest_filename)
  # KIT-048: the in-memory session's RDS write is retired; every export runs through the owner's publication request.
  if (is.null(publicationRequest)) cli::cli_abort("the session export needs the owner's publication request", class = "saved_entity_scope")
  publication <- runWorkflowLegacyExport(sessionData, sourceDir,
    publicationRequest$request_id, timestamp_str, serializeFn = saveRdsFn)
  messageFn(sprintf("*** EXPORT: Session data saved to: %s ***", session_filepath))
  messageFn(sprintf("*** EXPORT: Latest version saved to: %s ***", latest_filepath))

  saveProtNormExportMetadataFiles(
    sessionData = sessionData,
    sourceDir = sourceDir,
    saveRdsFn = saveRdsFn,
    fileExistsFn = fileExistsFn,
    messageFn = messageFn,
    strict = !is.null(publicationRequest)
  )

  summary_content <- buildProtNormExportSummaryContent(
    sessionData = sessionData,
    sessionFilename = session_filename,
    timeFn = timeFn,
    formatTimeFn = formatTimeFn
  )
  summary_filepath <- file.path(sourceDir, "filtered_session_summary.txt")
  writeLinesFn(summary_content, summary_filepath)

  artifacts <- list(
    sessionFilename = session_filename,
    sessionFilepath = session_filepath,
    latestFilepath = latest_filepath,
    summaryFilepath = summary_filepath
  )
  if (!is.null(publication)) artifacts$publication <- publication
  artifacts
}

runProtNormExportSessionWorkflow <- function(
  workflowData,
  normData,
  input,
  sourceDir,
  withProgressFn = shiny::withProgress,
  incProgressFn = shiny::incProgress,
  collectSessionDataFn = collectProtNormExportSessionData,
  saveExportArtifactsFn = saveProtNormExportArtifacts,
  messageFn = message,
  serializeSessionFn = saveRDS
) {
  manager <- if (is.list(workflowData) || is.environment(workflowData)) workflowData$state_manager
  withDIAStateScope(manager, function() {
  candidate <- inherits(manager, "DIAStateAdapter")
  on.exit(if (candidate) {
    manager$.context$working <- new.env(parent = emptyenv())
  }, add = TRUE)
  if (isDIANativeSession(manager)) return(withProgressFn(message = "Exporting native DIA session...", value = 0, {
    incProgressFn(0.2, detail = "Packaging committed checkpoints without hydrating history...")
    collected <- collectDIANativeSessionMetadata(workflowData, normData, input)
    collected$metadata$project_identity <- ensureTrxSessionProject(sourceDir)
    # What a later load compares the project with (the Summary's refresh keeps this export's).
    collected$metadata$project_inputs <- diaProjectInputFingerprint(sourceDir)
    # Where the last design save could not write the project's files, the record is of the list this file holds.
    collected$metadata$project_inputs["contrasts"] <- list(diaRecordedComparisons(manager$.context,
      collected$metadata$contrasts_tbl$contrasts, sourceDir))
    # A load says so: the project's files did not hold this design when it was exported.
    if (omicsDesignFilesAreBehind(manager)) collected$metadata$design_files_behind <- TRUE
    prepare_outputs <- function(metadata, request) {
      saveProtNormExportMetadataFiles(metadata, sourceDir, messageFn = messageFn, strict = TRUE)
      for (field in c("aa_seq_tbl_final", "uniprot_dat_cln")) {
        value <- metadata[[field]]
        if (is.data.frame(value) && nrow(value) > 0L) {
          saveRDS(value, file.path(sourceDir, paste0(field, ".RDS")))
        }
      }
      summary <- buildProtNormExportSummaryContent(metadata, request$archive_name,
        timeFn = function() metadata$export_timestamp)
      writeLines(summary, file.path(sourceDir, "filtered_session_summary.txt"))
      files <- file.path(sourceDir, c("accession_cleanup_results.RDS", "qc_params.RDS",
        "fasta_metadata.RDS", "ruv_optimization_results.RDS", "mixed_species_analysis.RDS",
        "aa_seq_tbl_final.RDS", "uniprot_dat_cln.RDS", "filtered_session_summary.txt"))
      syncWorkflowExportPaths(c(files[file.exists(files)], sourceDir), sourceDir)
    }
    result <- runDIANativeSessionExport(manager, collected$metadata, sourceDir,
      extra_references = collected$references,
      dependencies = collectDIANativeGuiFiles(manager, collected$metadata),
      prepare_outputs = prepare_outputs)
    publication <- result$publication
    incProgressFn(0.8, detail = "Export complete")
    list(sessionData = NULL, exportArtifacts = list(
      sessionFilename = basename(publication$archive_path), sessionFilepath = publication$archive_path,
      latestFilepath = publication$latest_path, summaryFilepath = file.path(sourceDir, "filtered_session_summary.txt"),
      publication = publication))
  }))
  if (candidate) return(withProgressFn(message = "Exporting filtered session data...", value = 0, {
    incProgressFn(0.2, detail = "Gathering data and publishing outputs...")
    result <- runDIAOwnedSessionExport(manager, workflowData, normData,
      input, sourceDir, collectSessionDataFn, saveExportArtifactsFn, serializeSessionFn)
    incProgressFn(0.8, detail = "Export complete")
    result
  }))
  withProgressFn(message = "Exporting filtered session data...", value = 0, {
    incProgressFn(0.2, detail = "Gathering data...")
    session_data <- collectSessionDataFn(
      workflowData = workflowData,
      normData = normData,
      input = input,
      messageFn = messageFn
    )

    incProgressFn(0.4, detail = "Saving to file...")
    export_artifacts <- saveExportArtifactsFn(
      sessionData = session_data,
      sourceDir = sourceDir,
      messageFn = messageFn
    )

    incProgressFn(0.2, detail = "Creating latest version...")
    incProgressFn(0.1, detail = "Saving metadata files...")
    incProgressFn(0.1, detail = "Creating summary...")

    list(sessionData = if (candidate) NULL else session_data, exportArtifacts = export_artifacts)
  })
  })
}

handleProtNormExportError <- function(
  error,
  showNotificationFn = shiny::showNotification,
  messageFn = message
) {
  messageFn(paste("*** ERROR in session export:", error$message, "***"))
  showNotificationFn(
    paste("Error exporting session:", error$message),
    type = "error",
    duration = 10
  )

  invisible(NULL)
}

resolveProtNormPreNormalizationState <- function(
  history,
  preNormalizationStates = c(
    "protein_replicate_filtered",
    "imputed",
    "replicate_filtered",
    "sample_filtered",
    "protein_peptide_filtered",
    "intensity_filtered",
    "precursor_rollup",
    "qvalue_filtered",
    "raw_data_s4",
    "protein_s4_initial"
  )
) {
  matching_states <- intersect(rev(history), preNormalizationStates)

  if (length(matching_states) == 0) {
    return(NULL)
  }

  matching_states[[1]]
}

#' The proteomics Reset's state change (KIT-225; KIT-182 F-b): the table the last normalisation started from becomes
#' current again. With no state manager nothing is reverted, as before. When the active history holds no
#' normalisation-tab state there is nothing to undo: no state is selected and Quality Control is left as it is.
#' Otherwise the recorded source (`normalization_input_reference`, else the pre-normalisation figures' source
#' `qc_sources$pre_normalization`) is found by its saved identity among the active history's states (the last such
#' position) and selected; when no state holds it, the reset is refused before anything changes.
#' @param workflowData The workflow bus (`state_manager`).
#' @param normData The tab's state, which holds the recorded normalisation source.
#' @param messageFn Logger.
#' @return `list(previousState, revertedS4)`: the selected state's name and reference, or NULL for both. An error of
#'   class `prot_norm_reset_source_unknown` when the recorded source is in no state of the active history.
#' @noRd
revertProtNormStateManagerToPreNormalization <- function(
  workflowData,
  normData = NULL,
  messageFn = message
) {
  manager <- workflowData$state_manager
  if (is.null(manager)) {
    messageFn("*** WARNING: workflow_data$state_manager is NULL - cannot revert state ***")
    return(list(previousState = NULL, revertedS4 = NULL))
  }

  history <- diaStateHistory(manager)
  if (!any(history %in% c("normalized", "ruv_corrected", "ruv_covariates", "correlation_filtered"))) {
    messageFn("*** RESET: no normalisation state in the active history; quality control left as it is ***")
    return(list(previousState = NULL, revertedS4 = NULL))
  }

  source <- normData$normalization_input_reference %||% manager$.context$snapshot$qc_sources$pre_normalization
  held <- vapply(history, function(state) {
    !is.null(source$entity_id) && identical(getDIAStateReference(manager, state)$entity_id, source$entity_id)
  }, logical(1), USE.NAMES = FALSE)
  if (!any(held)) {
    rlang::abort(paste0("the table this normalisation started from can no longer be found in this session (for ",
      "example, the design was saved again after the normalisation, or the project was saved without that table), so ",
      "nothing was reset. In the Quality control tab press \"Undo last step\" until the step you want is current, then press ",
      "\"Run Normalisation & RUV\" again."), class = "prot_norm_reset_source_unknown")
  }

  previous_state <- history[[max(which(held))]]
  reverted_s4 <- selectDIAStateReference(manager, previous_state)
  messageFn(sprintf(
    "*** RESET: Reverted R6 state manager to '%s' (the normalisation's recorded source) ***",
    previous_state
  ))

  list(previousState = previous_state, revertedS4 = reverted_s4)
}

resetProtNormReactiveState <- function(
  normData,
  workflowData
) {
  normData$normalization_input_reference <- NULL
  if (!is.null(normData$ruv_covariates_input_reference)) normData$ruv_covariates_input_reference <- NULL
  normData$normalization_complete <- FALSE
  normData$ruv_complete <- FALSE
  normData$ruv_covariates_complete <- FALSE
  normData$ruv_record_result <- NULL
  normData$ruv_design_result <- NULL
  normData$correlation_filtering_complete <- FALSE
  normData$correlation_listed <- NULL # the removed samples the page listed
  normData <- setDIAOwnedPayload(normData, "normalized_protein_obj", NULL)
  normData <- setDIAOwnedPayload(normData, "ruv_normalized_obj", NULL)
  normData <- setDIAOwnedPayload(normData, "correlation_filtered_obj", NULL)
  normData$best_k <- NULL
  normData$control_genes_index <- NULL
  normData$correlation_vector <- NULL
  normData$correlation_threshold <- NULL
  normData$final_qc_plot <- NULL
  normData$final_filtering_plot <- NULL
  normData$post_norm_filtering_plot <- NULL
  normData$filtering_summary_text <- NULL
  normData$ruv_optimization_result <- NULL
  normData$ruv_optimization_table <- NULL

  workflowData$ruv_normalised_for_da_analysis_obj <- NULL
  workflowData$da_analysis_results_list <- NULL
  if (protNormRuvFailed(workflowData)) workflowData$ruv_run_failed <- FALSE
  workflowData$state_update_trigger <- Sys.time()
  updated_status <- workflowData$tab_status
  updated_status$normalization <- "pending"
  updated_status$differential_expression <- "disabled"
  workflowData$tab_status <- updated_status

  invisible(NULL)
}

#' The reset's output: the correlation summary's default text (each correlation step assigns that output its own
#' text). KIT-122 (audit F10): the filtering and RUV summaries are not reassigned here; they render the tab's state
#' (`registerProtNormRenderOutputs`), which `resetProtNormReactiveState` clears, so they show their placeholders after a
#' reset and a later run's summaries again (a constant assigned here stayed for the rest of the session).
#' @noRd
resetProtNormOutputs <- function(
  output,
  renderTextFn = shiny::renderText
) {
  output$correlation_filter_summary <- renderTextFn(
    getProtNormDefaultCorrelationFilterSummaryText()
  )

  invisible(NULL)
}

#' The Reset's notice (KIT-225; drafts, VAL-41): the step returned to as the Quality Control tab names it
#' (`DIA_QC_STEP_TITLES`; an untitled state by the fallback of `diaPreNormalisationStepName`), or, with no state
#' selected, that Quality Control was left as it is.
#' @param previousState The selected state's name, or NULL.
#' @return The notice text.
#' @noRd
buildProtNormResetNotificationMessage <- function(
  previousState
) {
  if (is.null(previousState)) {
    return(paste(
      "Normalisation reset: no normalisation result was current, so the Quality control steps were left",
      "as they are."
    ))
  }

  title <- if (previousState %in% names(DIA_QC_STEP_TITLES)) {
    DIA_QC_STEP_TITLES[[previousState]]
  } else {
    "the peptide quality-control steps"
  }
  sprintf("Normalisation reset: the current table is again the one the normalisation started from (%s).", title)
}

runProtNormResetWorkflow <- function(
  workflowData,
  normData,
  output,
  revertStateManagerFn = revertProtNormStateManagerToPreNormalization,
  resetReactiveStateFn = resetProtNormReactiveState,
  resetOutputsFn = resetProtNormOutputs,
  buildNotificationMessageFn = buildProtNormResetNotificationMessage,
  showNotificationFn = shiny::showNotification,
  messageFn = message
) {
  at_press <- normRunStartState(workflowData)
  reset_result <- revertStateManagerFn(
    workflowData = workflowData,
    normData = normData,
    messageFn = messageFn
  )

  resetReactiveStateFn(
    normData = normData,
    workflowData = workflowData
  )

  resetOutputsFn(
    output = output
  )

  # KIT-276: the RUV summary of the limpa route's cleared RUV run goes with it (`resetProtNormOutputs` does not assign it:
  # KIT-122 F10; the other routes' summaries render the tab's state).
  if (identical(tryCatch(workflowData$state_manager$workflow_type, error = function(e) NULL), "DIA_LIMPA")) {
    output$ruv_covariates_summary <- shiny::renderText("")
  }

  showNotificationFn(
    buildNotificationMessageFn(reset_result$previousState),
    type = "warning",
    duration = 5
  )

  settleNormResetSteps(workflowData, at_press, "proteomics")

  messageFn("*** RESET: Normalization reset completed successfully ***")

  invisible(reset_result)
}

handleProtNormResetError <- function(
  error,
  showNotificationFn = shiny::showNotification,
  messageFn = message
) {
  messageFn(paste("*** ERROR in normalization reset:", error$message, "***"))
  showNotificationFn(
    paste("Error resetting normalisation:", error$message),
    type = "error",
    duration = 10
  )

  invisible(NULL)
}
