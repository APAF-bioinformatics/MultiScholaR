#' Record the chosen between-sample normalisation method on the workflow bus configuration.
#' @param workflowData Proteomics workflow bus (`reactiveValues` or environment) or NULL.
#' @param normMethod Method name chosen in the GUI.
#' @return NULL invisibly; a bus without a configuration is left untouched.
#' @noRd
recordProtNormMethod <- function(workflowData, normMethod) {
  if (is.null(workflowData)) return(invisible(NULL))
  config_list <- shiny::isolate(workflowData$config_list)
  if (is.null(config_list)) return(invisible(NULL))
  config_list$normaliseBetweenSamples$method <- normMethod
  workflowData$config_list <- config_list
  invisible(NULL)
}

runProtNormBetweenSamplesStep <- function(
  currentS4,
  normMethod,
  normData,
  proteinQcDir = NULL,
  workflowData = NULL,
  normaliseBetweenSamplesFn = normaliseBetweenSamples,
  captureCheckpointFn = .capture_checkpoint,
  saveMatrixFn = vroom::vroom_write,
  messageFn = message
) {
  messageFn("*** STEP 1: Starting between-samples normalization ***")

  recordProtNormMethod(workflowData, normMethod)

  normalized_s4 <- normaliseBetweenSamplesFn(currentS4, normalisation_method = normMethod)
  normalized_s4 <- inheritDIAExecutionSource(normalized_s4, getDIAActiveManager(),
    attr(currentS4, "dia_component_source", exact = TRUE))
  normData <- setDIAOwnedPayload(normData, "normalized_protein_obj", normalized_s4)

  captureCheckpointFn(normalized_s4, "cp05", "normalised")

  messageFn("*** STEP 1: Between-samples normalization completed ***")

  tryCatch({
    if (!is.null(proteinQcDir)) {
      saveMatrixFn(
        normalized_s4@protein_quant_table,
        file.path(proteinQcDir, "normalized_protein_matrix_pre_ruv.tsv")
      )
      messageFn("*** STEP 1b: Saved post-normalization protein matrix to protein_qc_dir ***")
    }
  }, error = function(e) {
    messageFn(paste("Warning: Could not save post-normalization matrix:", e$message))
  })

  normalized_s4
}

#' The RUV mode choices of the normalisation tab by workflow type (KIT-041): the DIA_LIMPA route computes the
#' RUV-III factors as covariates after the correlation filter (or skips RUV); every other type keeps the
#' automatic / manual / skip correction modes the UI ships.
#' @noRd
protNormRuvModeChoices <- function(workflowType = NULL) {
  if (identical(workflowType, "DIA_LIMPA")) {
    # KIT-056: the DIA route's form as a second mode; the same fit, k and controls, the matrix corrected instead.
    return(list("RUV-III factors as covariates (earlier controls)" = "covariates", "RUV-III correction of the quantified matrix" = "correction", "Skip RUV" = "skip"))
  }
  list("Automatic" = "automatic", "Manual (advanced users)" = "manual", "Skip RUV (troublesome datasets)" = "skip")
}

#' The RUV-covariates action of the normalisation tab on the DIA_LIMPA route (KIT-041/053): after the correlation
#' sub-step (applied or skipped), the `apply_ruv_covariates` button runs the `protein_ruv_covariates` declaration
#' through `runDIAReferenceRuvCovariates` (or records a skip when the tab's RUV mode is `skip`) and writes the
#' tab's `ruv_covariates_summary`.
#' @noRd
runProtNormRuvCovariatesObserver <- function(input, output, workflowData, normData, experimentPaths, omicType, experimentLabel,
                                             generateRuvCorrectedQcFn, getRuvGroupingVariableFn,
                                             renderTextFn = shiny::renderText,
                                             showNotificationFn = shiny::showNotification, messageFn = message) {
  manager <- workflowData$state_manager
  if (!identical(tryCatch(manager$workflow_type, error = function(e) NULL), "DIA_LIMPA")) return(invisible(NULL))
  # The covariates and the choice of no RUV are refused while a step runs, as every step button is (not queued).
  if (workflowPressRefused(own = "ruv_covariates")) return(invisible(NULL))
  # KIT-306 (VAL-498): `requested` from the press on (after the correlation precondition, so the design section's input refusals
  # count; the Skip branch resets it); a failure then settles the marker by the head (`settleProtNormRuvRequest`).
  requested <- FALSE
  tryCatch({
    if (!isTRUE(normData$correlation_filtering_complete)) {
      # KIT-345 (P02): a refused press with a RUV design other than none selected leaves the tab unfinished too, so the
      # differential analysis cannot run without the RUV factors the user chose.
      requested <- protNormRuvDesignSelected(input, workflowData)
      stop("apply or skip the correlation filter first: it is still running or has not been applied. Then press \"Compute RUV-III Covariates\" again.")
    }
    # G1-06: before the choice is read and before anything is stored, Apply and Skip alike.
    withDIAStateScope(manager, function() assertDIARuvCovariatesCurrent(manager, normData))
    requested <- TRUE
    # KIT-129 fourth pass item 2: with the gate on, the RUV design section's choice gives the mode and the rules.
    normData$ruv_run_inputs <- omicNormRuvInputValues(input) # kept by a session (VAL-1254)
    choice <- omicNormRuvDesignChoice(omicNormRuvInput(input, workflowData), omicNormRuvRunTable("proteomics", "DIA_LIMPA"), "proteomics")
    mode <- protNormDiaRuvDesignMode(choice) %||% input$ruv_mode %||% "covariates"
    if (identical(mode, "skip")) {
      requested <- FALSE
      # KIT-129 fourth pass item 3: under the gate the design none is what was done.
      omicNormSetRuvDesignResult(normData, if (identical(choice$ruv_design, "none")) omicNormRuvDesignResult("none", NA, NA, NA, list()), "proteomics")
      # KIT-276 (VAL-346 Q1): after a covariates or correction run the Skip takes that result out of the analysis.
      if (protNormLimpaRebuildAtCorrelation(manager)) return(runProtNormRuvSkipAtRuvHead(input, output, workflowData, normData,
        experimentPaths, omicType, renderTextFn, showNotificationFn, messageFn))
      messageFn("*** RUV covariates skipped by the user (DIA with limpa) ***")
      normData$ruv_covariates_complete <- TRUE
      clearProtNormRuvCovariatesFailed(workflowData)
      markProtNormStepDone(workflowData)
      restoreProtNormCorrelationSummary(output, normData, renderTextFn)
      text <- "RUV-III covariates skipped by the user; the differential abundance model carries no W terms."
      output$ruv_covariates_summary <- renderTextFn(text)
      showNotificationFn("RUV-III covariates skipped. Ready for differential abundance analysis.", type = "message", duration = 10)
      return(invisible(NULL))
    }
    if (!mode %in% c("covariates", "correction")) stop("the RUV mode must be covariates, correction or skip")
    settings <- c(list(ruv_mode = mode, color_variable = input$color_variable, shape_variable = input$shape_variable),
      protNormDiaRuvDesignRules(choice))
    # KIT-174 (a), VAL-29: the RUV grouping warning (on this route declared technical replicates
    # are the replicate sets under every design).
    omicNormWarnRuvGrouping(workflowData, getRuvGroupingVariableFn(), mode, choice$ruv_design,
      technical = omicNormRuvHeadTechnicalReplicates(manager),
      showNotificationFn = showNotificationFn)
    # KIT-266 (VAL-308): when RUV was applied the DIA with limpa route's combined QC figure is rebuilt with its third column,
    # in the application here; on a managed session the worker builds it after the stage figures (`composite`).
    status_at_press <- shiny::isolate(workflowData$tab_status)
    finish <- function(accepted, build = TRUE) {
      if (build && isTRUE(shiny::isolate(normData$best_k) > 0)) buildDiaLimpaCombinedQcFigure(experimentPaths, omicType, mode, manager)
      finishProtNormRuvCovariates(accepted, mode, output, workflowData, normData, renderTextFn, showNotificationFn, messageFn,
        status_before = status_at_press)
    }
    # KIT-111 D3: on a managed session the declaration runs on the worker and the delivery finishes the tab.
    runner <- workflowOmicsManagedActions("proteomics")
    if (!is.null(runner)) return(dispatchProtNormRuvCovariates(runner, settings, workflowData, normData, experimentPaths,
      generateRuvCorrectedQcFn, getRuvGroupingVariableFn, function(accepted) finish(accepted, build = FALSE),
      function(e) reportProtNormRuvCovariatesError(e, output, renderTextFn, showNotificationFn, messageFn, workflowData),
      composite = function(failed) dispatchProtNormLimpaComposite(runner, workflowData, normData, experimentPaths, omicType,
        omicNormPlotAestheticsGetter(settings), failed)))
    # KIT-259 second correction (VAL-287; AUDIT-KIT-259-impl I04): after the completion notice, one warning names the
    # figures that could not be drawn, as after the normalisation.
    withProtNormFigureNotice({
      # KIT-266: an earlier run's markers of the RUV figures' placeholders go before the run (the list of replaced panels).
      removeDiaLimpaRuvMarkers(experimentPaths)
      accepted <- runDIAReferenceRuvCovariates(settings, workflowData, normData, experimentPaths, omicType, experimentLabel,
        generateRuvCorrectedQcFn, getRuvGroupingVariableFn)
      finish(accepted)
    }, showNotificationFn, step = "RUV-III covariates step")
  }, error = function(e) {
    settleProtNormRuvRequest(workflowData, requested)
    reportProtNormRuvCovariatesError(e, output, renderTextFn, showNotificationFn, messageFn, workflowData)
  })
}

#' Whether a RUV correction (any design but none, and not the Skip mode) is selected on the DIA with limpa tab (KIT-345, P02);
#' FALSE when the selection cannot be read.
#' @noRd
protNormRuvDesignSelected <- function(input, workflowData) {
  tryCatch({
    choice <- omicNormRuvDesignChoice(omicNormRuvInput(input, workflowData), omicNormRuvRunTable("proteomics", "DIA_LIMPA"), "proteomics")
    mode <- protNormDiaRuvDesignMode(choice) %||% input$ruv_mode %||% "covariates"
    !identical(mode, "skip")
  }, error = function(e) FALSE)
}

#' The texts of a failed RUV covariates request on the DIA with limpa route (KIT-306, VAL-498; DRAFTS for the owner's
#' wording pass, VAL-41): `stopped` ends the error notice, `correlation` replaces the correlation step's "Ready" sentence
#' while the request stands failed, `da` refuses the differential analysis, `export` the tab's session export, `summary` the Summary's saves.
#' @noRd
protNormRuvFailedTexts <- function() {
  # A5: the option's name and place are those on screen (the design section at the top of the tab, or the mode radio's "Skip RUV" in the options).
  skip <- protNormNoRuvPhrase()
  # Choosing the option alone does not end a failed request: the press of the RUV button does (F-1).
  confirm <- " and press 'Compute RUV-III Covariates' to confirm"
  list(
    stopped = paste0("The normalisation is not finished: the RUV-III step did not run, so the RUV-III factors are not in the model. ",
      "Compute the RUV-III covariates again (with other settings if needed), or choose ", skip, confirm, " that you go on without the correction."),
    correlation = paste0("The normalisation is not finished: the RUV-III step did not run. Compute the RUV-III covariates ",
      "again, or choose ", skip, confirm, ", before the differential analysis."),
    export = paste0("The session cannot be exported yet: the RUV-III step did not run, so the RUV-III factors are not in the model. ",
      "Compute the RUV-III covariates again, or choose ", skip, confirm, ", then export."),
    summary = paste0("The results cannot be saved yet: the RUV-III step did not run, so the RUV-III factors are not in the model. ",
      "Go back to the Normalisation tab and compute the RUV-III covariates again, or choose ", skip, confirm, ", then save."),
    da = paste0("The differential analysis cannot run yet: the RUV-III step did not run, so the RUV-III factors are not in the model. ",
      "Go back to the Normalisation tab and compute the RUV-III covariates again, or choose ", skip, confirm, " that you go on without the correction."))
}

#' The no-RUV choice with its place on screen, for the refusal texts: "'No removal of unwanted variation' at the top of the
#' Normalization tab" (the design section), or "'Skip RUV' in the options of the Normalization tab" (the mode radio, section off).
#' @noRd
protNormNoRuvPhrase <- function() paste0("'", protNormNoRuvLabel(), "' ",
  if (omicGuiRuvDesignEnabled("proteomics")) "at the top of the Normalisation tab" else "in the options of the Normalisation tab")

#' The name of the no-RUV choice as it is on screen on the DIA with limpa tab: the RUV design section's label, or the
#' mode radio's "Skip RUV" when the section is off.
#' @noRd
protNormNoRuvLabel <- function() if (omicGuiRuvDesignEnabled("proteomics")) "No removal of unwanted variation" else "Skip RUV"

#' Whether the differential analysis must wait for the RUV-III result (KIT-345, P02; VAL-832): on DIA with limpa a RUV design other
#' than none is selected (published on the bus by the normalisation tab) and the current state is not a RUV state, which covers a
#' button never pressed, a correlation filter applied again after RUV, and a restored session. FALSE when nothing is published.
#' @noRd
protNormRuvPendingForDa <- function(workflowData) {
  if (!(is.list(workflowData) || is.environment(workflowData) || inherits(workflowData, "reactivevalues"))) return(FALSE)
  if (!isTRUE(shiny::isolate(workflowData$ruv_correction_selected))) return(FALSE)
  manager <- shiny::isolate(workflowData$state_manager)
  if (!identical(tryCatch(manager$workflow_type, error = function(e) NULL), "DIA_LIMPA")) return(FALSE)
  !isTRUE(tryCatch(manager$current_state, error = function(e) NULL) %in% c("ruv_covariates", "ruv_corrected"))
}

#' The refusal of the differential analysis while the RUV-III result is missing (KIT-345; DRAFT).
#' @noRd
protNormRuvPendingText <- function() paste0("Differential analysis needs the RUV-III covariates for the current data: press ",
  "'Compute RUV-III Covariates' on the Normalisation tab, or choose ", protNormNoRuvPhrase(), ".")

#' What the correlation step says in place of "Ready for differential expression analysis." while the RUV choice still has to be
#' applied (A3): NULL when nothing is pending.
#' @noRd
protNormRuvNextStepText <- function(workflowData) {
  if (!protNormRuvPendingForDa(workflowData)) return(NULL)
  paste0("Next: press 'Compute RUV-III Covariates' at the top of the page to apply your RUV choice; the differential analysis needs it.")
}

#' Whether a RUV covariates request stands failed (KIT-306); read outside a reactive context too.
#' @noRd
protNormRuvFailed <- function(workflowData) {
  # The bus is a list, an environment or a reactiveValues; callers that pass anything else (test fakes) have no marker.
  if (!(is.list(workflowData) || is.environment(workflowData) || inherits(workflowData, "reactivevalues"))) return(FALSE)
  isTRUE(shiny::isolate(workflowData$ruv_run_failed))
}

#' Settles the marker after a failed RUV covariates request by what the head holds (KIT-306, AUDIT-KIT-306 F01): when the head is
#' a RUV state (`ruv_covariates`, `ruv_corrected`) the result stands and the differential analysis has its W, so the marker is
#' cleared (a failure in the publication half, in the figures, or a failed re-request over an earlier result); otherwise a request
#' that was made leaves the tab unfinished.
#' @param workflowData The workflow bus.
#' @param requested TRUE when the failing press had made its request.
#' @return NULL, invisibly.
#' @noRd
settleProtNormRuvRequest <- function(workflowData, requested) {
  head <- tryCatch(workflowData$state_manager$current_state, error = function(e) NULL)
  if (isTRUE(head %in% c("ruv_covariates", "ruv_corrected"))) {
    clearProtNormRuvCovariatesFailed(workflowData)
    # The correlation filter left the mark to do while RUV-III was owed; a result that stands has paid it.
    if (isTRUE(requested)) markProtNormStepDone(workflowData)
  } else if (isTRUE(requested)) markProtNormRuvCovariatesFailed(workflowData)
  invisible(NULL)
}

#' A RUV covariates request that failed leaves the tab unfinished (KIT-306, VAL-498): the marker on the workflow bus, the
#' normalisation back to pending and the differential analysis closed. The correlation step does not complete the tab
#' while it stands, and the differential analysis refuses.
#' @param workflowData The workflow bus.
#' @return NULL, invisibly.
#' @noRd
markProtNormRuvCovariatesFailed <- function(workflowData) {
  workflowData$ruv_run_failed <- TRUE
  status <- workflowData$tab_status
  status$normalization <- "pending"
  status$differential_expression <- "disabled"
  workflowData$tab_status <- status
  invisible(NULL)
}

#' A RUV covariates result, or the explicit Skip RUV, ends the failed request (KIT-306): when the marker stood, it goes and the
#' tab is complete again, as the correlation step left it. Without the marker, nothing changes.
#' @param workflowData The workflow bus.
#' @return NULL, invisibly.
#' @noRd
clearProtNormRuvCovariatesFailed <- function(workflowData) {
  if (!protNormRuvFailed(workflowData)) return(invisible(NULL))
  workflowData$ruv_run_failed <- FALSE
  status <- workflowData$tab_status
  status$normalization <- "complete"
  status$differential_expression <- "pending"
  workflowData$tab_status <- status
  invisible(NULL)
}

#' The correlation filter's summary as it reads once no RUV-III step is owed: the filter wrote it saying the step had
#' not run, or was next. Nothing where it did not.
#' @noRd
restoreProtNormCorrelationSummary <- function(output, normData, renderTextFn) {
  text <- normData$correlation_summary_ready
  if (is.null(text)) return(invisible(NULL))
  normData$correlation_summary_ready <- NULL
  output$correlation_filter_summary <- renderTextFn(text)
  invisible(NULL)
}

#' G3-19: the step bar marks Normalisation done once the RUV-III step has run or was skipped.
#' @noRd
markProtNormStepDone <- function(workflowData) {
  status <- shiny::isolate(workflowData$tab_status)
  if (is.null(status$normalization)) return(invisible(NULL))
  status$normalization <- "complete"
  if (identical(status$differential_expression, "disabled")) status$differential_expression <- "pending"
  workflowData$tab_status <- status
  invisible(NULL)
}

#' The texts of the RUV step's Skip and of the correlation filter applied again after a RUV step (KIT-276; drafts for the
#' owner's wording pass, VAL-41).
#' @noRd
protNormRuvSkipTexts <- function() list(
  skipped = paste0("RUV-III skipped. The earlier RUV-III result is set aside: the differential analysis will use the ",
    "correlation-filtered table without RUV factors or correction."),
  run_da = " Run the differential analysis again.",
  reapplied = paste0("The correlation filter was applied again, so the table no longer carries the RUV-III result. ",
    "Compute the RUV-III covariates again to use them."),
  busy = "A step is still running. Press \"Compute RUV-III Covariates\" again when it has finished.")

#' The tab's RUV holders after the table no longer carries a RUV result (KIT-276): k, controls, the sweep and its table, and
#' the workflow's copy of the sweep. `ruv_covariates_input_reference` stays, so a later RUV run starts from the same table.
#' @noRd
clearProtNormRuvHolders <- function(normData, workflowData) {
  normData$best_k <- NULL
  normData$control_genes_index <- NULL
  normData$ruv_optimization_result <- NULL
  normData$ruv_optimization_table <- NULL
  workflowData$ruv_optimization_result <- NULL
  invisible(NULL)
}

#' "Skip RUV" at a RUV head on DIA with limpa (KIT-276, VAL-346 Q1): refused while the managed runner has a step active;
#' otherwise the head goes back to `correlation_filtered` (the history is cut there; no commit), the tab's holders point at
#' it and the RUV holders are cleared, the RUV run's project file goes, Figure 1 is rebuilt with two columns (dispatched to
#' the worker on a managed session, after the state scope has closed), and a differential analysis or enrichment made on
#' the RUV table reads as not current.
#' @return TRUE when the Skip was done, FALSE when refused, invisibly.
#' @noRd
runProtNormRuvSkipAtRuvHead <- function(input, output, workflowData, normData, experimentPaths, omicType, renderTextFn,
                                        showNotificationFn, messageFn) {
  manager <- workflowData$state_manager
  texts <- protNormRuvSkipTexts()
  runner <- workflowOmicsManagedActions("proteomics")
  if (!is.null(runner) && !is.null(shiny::isolate(runner$step$active()))) {
    logger::log_warn("A press of the RUV-III Skip was refused: a step is running")
    showNotificationFn(texts$busy, type = "warning", duration = NULL)
    return(invisible(FALSE))
  }
  analysed <- identical(workflowDaResultStatus(manager), "current") ||
    !is.null(withDIAStateScope(manager, function() diaEnrichmentProduct(manager)))
  status_before <- shiny::isolate(workflowData$tab_status)
  messageFn("*** RUV-III skipped after a RUV run (DIA with limpa): back to the correlation-filtered table ***")
  accepted <- withDIAStateScope(manager, function() {
    selectDIAStateReference(manager, "correlation_filtered")
    getDIAStateReference(manager)
  })
  clearProtNormRuvHolders(normData, workflowData)
  normData$ruv_normalized_obj <- accepted
  normData$correlation_filtered_obj <- accepted
  workflowData$ruv_normalised_for_da_analysis_obj <- accepted
  normData$ruv_covariates_complete <- TRUE
  clearProtNormRuvCovariatesFailed(workflowData)
  restoreProtNormCorrelationSummary(output, normData, renderTextFn)
  removeProtNormLeftoverRuvResults(experimentPaths)
  workflowData$state_update_trigger <- Sys.time()
  text <- paste0(texts$skipped, if (analysed) texts$run_da)
  output$ruv_covariates_summary <- renderTextFn(text)
  showNotificationFn(text, type = "message", duration = 10)
  if (is.null(runner)) {
    buildDiaLimpaCombinedQcFigure(experimentPaths, omicType, "skip", manager)
  } else {
    dispatchProtNormLimpaComposite(runner, workflowData, normData, experimentPaths, omicType,
      omicNormPlotAestheticsGetter(list(color_variable = input$color_variable, shape_variable = input$shape_variable)),
      function(e) reportProtNormRuvCovariatesError(e, output, renderTextFn, showNotificationFn, messageFn))
  }
  settleNormReplacedSteps(workflowData, status_before, "proteomics")
  invisible(TRUE)
}

#' The DIA with limpa RUV mode of the RUV design section's choice (KIT-129 fourth pass item 2): the legacy designs'
#' covariates and correction modes, `skip` for none, the covariates mode for the new designs; NULL without a choice.
#' @param choice `omicNormRuvDesignChoice`'s value, or NULL.
#' @noRd
protNormDiaRuvDesignMode <- function(choice) {
  if (is.null(choice)) return(NULL)
  switch(choice$ruv_design, legacy_correction = "correction", none = "skip", "covariates")
}

#' The DIA with limpa declared rules of the RUV design section's choice (KIT-129 fourth pass item 2), by the names
#' `diaRuvCovariatesRequestParameters` reads: the design's control rule (all proteins for the recommended design and the
#' technical-replicate design, which the route computes on the declared units either way), the k rule, the typed k, the
#' supplied list and the seed. An empty list without a new design: today's request.
#' @noRd
protNormDiaRuvDesignRules <- function(choice) {
  if (is.null(choice) || isTRUE(choice$legacy) || identical(choice$ruv_design, "none")) return(list())
  rule <- c(groups_all_features = "all_features", technical_replicates = "all_features", supplied_controls = "supplied_list",
    first_pass_nulls = "first_pass_drop_top_25", batch_in_model = "all_features",
    groups_all_features_batch = "all_features")[[choice$ruv_design]]
  # KIT-314: the batch designs name the design's batch column; the batch alone in the model gives no k rule or seed.
  list(ruv_control_rule = rule, ruv_k_rule = choice$ruv_k_rule, ruv_k = choice$ruv_k, ruv_control_ids = choice$ruv_control_ids,
    ruv_k_seed = choice$ruv_k_seed, ruv_design = choice$ruv_design, ruv_batch_column = choice$ruv_batch_column)
}

#' The classic normalisation's settings under the RUV design section's choice (KIT-129 fourth pass item 2): the new
#' design, its k rule and seed and its supplied list (`diaNormalizationRequest` sends them), the step's mode from the rule (the typed k under
#' `manual`, the estimated number or the separation rule under `automatic`), and the design `none` with the skip mode.
#' A legacy design, or no choice, keeps today's settings.
#' @param settings `resolveProtNormReferenceSettings`' list.
#' @param choice `omicNormRuvDesignChoice`'s value, or NULL.
#' @return `settings`.
#' @noRd
applyProtNormRuvDesign <- function(settings, choice) {
  if (is.null(choice) || isTRUE(choice$legacy)) return(settings)
  if (identical(choice$ruv_design, "none")) {
    settings$ruv_mode <- "skip"
    settings$ruv_design <- "none"
    return(settings)
  }
  # KIT-314: the batch alone in the model runs with the skip mode, naming the batch column.
  if (identical(choice$ruv_design, "batch_in_model")) {
    settings$ruv_mode <- "skip"
    settings$ruv_design <- "batch_in_model"
    settings$ruv_batch_column <- choice$ruv_batch_column
    return(settings)
  }
  if (identical(choice$ruv_design, "groups_all_features_batch")) settings$ruv_batch_column <- choice$ruv_batch_column
  settings$ruv_mode <- if (identical(choice$ruv_k_rule, "user")) "manual" else "automatic"
  if (!is.null(choice$ruv_k)) settings$ruv_k <- choice$ruv_k
  settings$ruv_design <- choice$ruv_design
  settings$ruv_k_rule <- choice$ruv_k_rule
  settings$ruv_k_seed <- choice$ruv_k_seed
  # KIT-129 fifth pass item 3: the supplied list (`diaNormalizationRequest` sends it under that design only).
  settings$ruv_control_ids <- choice$ruv_control_ids
  settings
}

#' The RUV covariates' completion on the tab (KIT-041/053/056), after the runner or the managed delivery: the RUV audit
#' trail, the summary text and the notice.
#' @param accepted The accepted reference.
#' @param mode `covariates` or `correction`.
#' @return `accepted`, invisibly.
#' @noRd
finishProtNormRuvCovariates <- function(accepted, mode, output, workflowData, normData, renderTextFn, showNotificationFn,
                                        messageFn, status_before = shiny::isolate(workflowData$tab_status)) {
  force(status_before)
  # KIT-306: the result is delivered, so a failed earlier request no longer stands.
  clearProtNormRuvCovariatesFailed(workflowData)
  markProtNormStepDone(workflowData)
  restoreProtNormCorrelationSummary(output, normData, renderTextFn)
  updateProtNormRuvAuditTrail(ruvK = normData$best_k, controlGenesIndex = normData$control_genes_index,
    percentageAsNegCtrl = normData$ruv_optimization_result$best_percentage, modeLabel = mode,
    workflowData = workflowData, messageFn = messageFn)
  result <- normData$ruv_optimization_result
  share <- result$best_percentage
  number <- sum(normData$control_genes_index, na.rm = TRUE)
  # supplied or all-protein controls have no share (DRAFT wording, VAL-41)
  controls <- paste0("negative controls", if (length(share) == 1L && !is.na(share)) sprintf(" %s%% (%d proteins)", share, number) else
    sprintf(": %d proteins", number), "; replicate structure ", result$replicate_structure)
  text <- if (identical(mode, "correction")) paste0("RUV-III correction applied to the quantified matrix: k = ", normData$best_k, "; ", controls,
    ". The corrected matrix and the DPC EList carry Y - W alpha; the DPC standard errors are kept as quantified; no W terms enter the DA model.\n",
    "State saved as: 'ruv_corrected'") else paste0("RUV-III covariates appended to the design: k = ", normData$best_k, if (isTRUE(normData$best_k > 0)) paste0(" (W", if (normData$best_k > 1) paste0("1..W", normData$best_k) else "1", ")"),
    "; ", controls, ". The quantified matrix is unchanged; the adjusted matrix is shown in the RUV-III-adjusted QC figures only.\n",
    "State saved as: 'ruv_covariates'")
  output$ruv_covariates_summary <- renderTextFn(text)
  showNotificationFn(if (identical(mode, "correction")) sprintf("RUV-III correction applied (k = %s). Ready for differential abundance analysis.", normData$best_k) else
    sprintf("RUV-III factors appended as covariates (k = %s). Ready for differential abundance analysis.", normData$best_k), type = "message", duration = 10)
  settleNormReplacedSteps(workflowData, status_before, "proteomics")
  invisible(accepted)
}

#' The RUV covariates' error on the tab: the summary text and the notice.
#' @noRd
reportProtNormRuvCovariatesError <- function(e, output, renderTextFn, showNotificationFn, messageFn, workflowData = NULL) {
  message <- paste("Error computing the RUV-III covariates:", omicNormRuvControlListHint(cli::ansi_strip(conditionMessage(e))))
  # KIT-306: while the request stands failed, the notice says the normalisation is not finished.
  if (protNormRuvFailed(workflowData)) message <- paste(message, protNormRuvFailedTexts()$stopped)
  messageFn(message)
  output$ruv_covariates_summary <- renderTextFn(message)
  showNotificationFn(message, type = "error", duration = 10)
  invisible(NULL)
}

#' One managed action of the proteomics normalisation tab (KIT-111 D3): the operation on its named `input` (a re-run's
#' source is not the head). A state-producing action names its state; the worker's commit description replaces the
#' context's config and description.
#' @noRd
protNormManagedAction <- function(operation, parameters, input, stateName, deliver) {
  list(operation = operation, parameters = parameters, input = input, deliver = deliver,
    context = if (!is.null(stateName)) list(state_name = stateName, config = list(), description = operation))
}

#' One managed QC-figures action of the tab (KIT-122, audit E1/F3): the worker saves the QC plot products of `source`
#' and, for a stage's figures, their images (`normalization-qc-figures`), so that the tab's generators and publication
#' halves, run after its delivery, find them saved and neither hydrate the state nor draw.
#' @param source The saved state reference the figures are of.
#' @param aesthetics `list(color_var, shape_var)`.
#' @param figures `stage`, `final_pca` or `composite` (`diaQcFiguresParameters`).
#' @param deliver `function(result)`, run in the owner's scope when the worker has delivered, after the session's
#'   store has indexed what the worker saved (`indexWorkflowHeadProducts`).
#' @param composite For `composite`: `list(product, ruv_mode)` (`diaQcFiguresParameters`).
#' @noRd
protNormFiguresAction <- function(source, aesthetics, figures = "stage", deliver = function(result) invisible(NULL),
                                  composite = NULL) {
  entry <- proteomicsDiaBinding$norm$figures
  protNormManagedAction(entry$operation, entry$parameters(aesthetics, figures, composite), source, NULL, function(result) {
    entry$accept(getDIAActiveManager())
    deliver(result)
  })
}

#' The figures actions of several sources, in their order; `deliver` is the last one's.
#' @noRd
protNormFiguresActions <- function(sources, aesthetics, deliver) {
  lapply(seq_along(sources), function(i) protNormFiguresAction(sources[[i]], aesthetics,
    deliver = if (i == length(sources)) deliver else function(result) invisible(NULL)))
}

#' The tab's dispatcher of stage figures that no button's sequence owns (the pre-normalisation QC on tab entry, an
#' aesthetics change; KIT-122): NULL on a session with no runner, where the tab draws in process as before.
#' @param workflowData The tab's bus.
#' @param getPlotAestheticsFn The tab's aesthetics getter.
#' @return NULL, or `function(sources, then, failed)`, which gives FALSE when nothing was dispatched because another
#'   module's action holds the application (the caller then draws in process): `sources(manager)` gives the saved references, read in the
#'   owner's scope when the actions start (a request that waited reads what the action before it left); `then()` runs in
#'   the last delivery; `failed(error)` hears a failure.
#' @noRd
protNormFiguresDispatcher <- function(workflowData, getPlotAestheticsFn) {
  runner <- workflowOmicsManagedActions("proteomics")
  if (is.null(runner)) return(NULL)
  manager <- workflowData$state_manager
  function(sources, then, failed) {
    # Another module's action (a QC step still completing when the tab is opened) holds the application: the runner
    # cannot queue behind it, so nothing is dispatched and the caller draws in process, as an unmanaged session does.
    application <- workflowSessionApplication(shiny::getDefaultReactiveDomain())
    if (!is.null(application$active) && is.null(shiny::isolate(runner$step$active()))) return(invisible(FALSE))
    tryCatch(runner$run(function() shiny::isolate({
      references <- Filter(isSavedWorkflowReference, withDIAStateScope(manager, function() sources(manager)))
      references <- references[!duplicated(vapply(references, function(reference) reference$entity_id, ""))]
      if (!length(references)) stop("there is no saved state to draw the QC figures of")
      protNormFiguresActions(references, getPlotAestheticsFn(), function(result) then())
    }), failed = failed), error = failed)
    invisible(TRUE)
  }
}

#' The managed DIA_LIMPA pass-through (KIT-122): the worker saves the QC figures of the source the pass-through will
#' designate (`diaLimpaPassThroughSource`), then the pass-through runs in the delivery, as it does in process.
#' @param settings The run's settings (its aesthetics).
#' @param passThrough `function()`, the in-process pass-through with its notice; `failed` `function(error)`.
#' @param experimentPaths The omic's project paths: KIT-257 removes the earlier run's own files when the action starts.
#' @param preQc KIT-266 (VAL-316 (1)): the tab's pre-normalisation figure generator. On a press that designates the head the
#'   actions start with the DPC-Quant state's figures, whose delivery draws it (the left column of Figure 1); NULL draws none.
#' @param composite KIT-266: `function()` giving the combined QC figure's action (`protNormLimpaCompositeAction`), the last of
#'   this run's actions on a press that designates the head: it follows the pass-through's delivery, which draws the post
#'   figures and writes the left column's notes, in the same run (no press that waited can come between them).
#' @return TRUE, invisibly, once dispatched.
#' @noRd
dispatchProtNormPassThrough <- function(runner, settings, workflowData, normData, passThrough, failed, experimentPaths = NULL,
                                        preQc = NULL, composite = NULL) {
  manager <- workflowData$state_manager
  held <- new.env(parent = emptyenv())
  stopped <- function(error) failed(protNormTagRemovedFiles(error, held$removed))
  runner$run(function() shiny::isolate({
    held$designates <- FALSE
    held$pre <- NULL
    source <- withDIAStateScope(manager, function() {
      assertDIAExportReady(manager, allow_action = "normalization")
      source <- diaLimpaPassThroughSource(manager, normData)
      # AUDIT-KIT-257-impl I01 (KIT-244 I07): only a press that designates the head makes the earlier files stale.
      held$designates <- identical(source$entity_id, getDIAStateReference(manager)$entity_id)
      held$removed <- if (held$designates) removeProtNormOwnFiles(experimentPaths, "normalization")
      if (held$designates && is.function(preQc) && setDiaLimpaPreNormalisationSource(manager))
        held$pre <- diaLimpaPreNormalisationSource(manager)
      source
    })
    aesthetics <- omicNormPlotAestheticsGetter(settings)()
    build <- isTRUE(held$designates) && is.function(composite)
    actions <- list(protNormFiguresAction(source, aesthetics, deliver = function(result) {
      passThrough()
      # KIT-266: the source check of the combined figure's left column, before the worker looks at the project.
      if (build) withDIAStateScope(manager, function() writeDiaLimpaPreNormalisationNotes(manager, experimentPaths$protein_qc_dir))
    }))
    # KIT-266 (S13): a pre figure that cannot be drawn is named now, as the classic route's redrawn one is.
    if (!is.null(held$pre)) actions <- c(list(protNormFiguresAction(held$pre, aesthetics, deliver = function(result) {
      withProtNormFigureNotice(preQc(), step = NULL)
      normData$pre_norm_qc_generated <- TRUE
    })), actions)
    if (build) actions <- c(actions, list(composite()))
    actions
  }), failed = stopped)
  invisible(TRUE)
}

#' The managed DIA_LIMPA route's combined QC figure (KIT-266): one `normalization-qc-figures` action (`limpa_composite`),
#' built by the worker from the stage images in the project (`saveWorkflowDiaLimpaCompositeFigure`), then the application's
#' delivery writes its files and KIT-259's list (`deliverDiaLimpaCompositeFigure`). The action is a function resolved when it
#' starts, so its layout is the head's then (a press that waited behind another reads what the action before it left); the
#' left column's source check and its labelled notes are written then too, before the worker looks at the project.
#' Dispatched from a run's `done`, never from inside a delivery (a run issued there queues behind presses that waited).
#' @param runner The omic's managed runner.
#' @param workflowData,normData The tab's bus and state.
#' @param experimentPaths The omic's project paths.
#' @param omicType The omic, which names the files.
#' @param aesthetics `function()` giving `list(color_var, shape_var)`.
#' @param failed `function(error)`.
#' @return TRUE, invisibly, once dispatched.
#' @noRd
dispatchProtNormLimpaComposite <- function(runner, workflowData, normData, experimentPaths, omicType, aesthetics, failed) {
  manager <- workflowData$state_manager
  runner$run(function() shiny::isolate({
    action <- protNormLimpaCompositeAction(manager, normData, experimentPaths, omicType, aesthetics)
    withDIAStateScope(manager, function() writeDiaLimpaPreNormalisationNotes(manager, experimentPaths$protein_qc_dir))
    list(action)
  }), failed = failed)
  invisible(TRUE)
}

#' The combined QC figure's managed action (KIT-266): the layout, the method and the input state are read from the head now.
#' @param manager,normData,experimentPaths,omicType As `dispatchProtNormLimpaComposite`.
#' @param aesthetics `function()` giving `list(color_var, shape_var)`.
#' @param mode The layout; NULL reads it from the head (`diaLimpaCompositeLayout`).
#' @return The action (`protNormFiguresAction`).
#' @noRd
protNormLimpaCompositeAction <- function(manager, normData, experimentPaths, omicType, aesthetics, mode = NULL) {
  state <- withDIAStateScope(manager, function() list(mode = mode %||% diaLimpaCompositeLayout(manager, normData),
    method = diaLimpaNormMethod(manager), source = getDIAStateReference(manager)))
  protNormFiguresAction(state$source, aesthetics(), "limpa_composite", function(result)
    deliverDiaLimpaCompositeFigure(manager, state, experimentPaths, omicType),
    list(ruv_mode = state$mode, norm_method = state$method))
}

#' The managed RUV covariates (DIA_LIMPA, KIT-111 D3): the gate, the source and the parameters as
#' `runDIAReferenceRuvCovariates` resolves them, the declaration on the worker, then the publication half and `finish`.
#' KIT-122: between the two, the worker saves the QC figures of the adjusted matrix the publication half draws.
#' @param settings `ruv_mode`, `color_variable`, `shape_variable`.
#' @param ruvQc,grouping The module's RUV QC callback and grouping function.
#' @param finish `function(accepted)`; `failed` `function(error)`.
#' @param composite KIT-266: `function(failed)`, which dispatches the combined QC figure's action after the stage figures
#'   (from the run's `done`), when RUV was applied.
#' @return TRUE, invisibly, once dispatched.
#' @noRd
dispatchProtNormRuvCovariates <- function(runner, settings, workflowData, normData, experimentPaths, ruvQc, grouping,
                                          finish, failed, composite = NULL) {
  manager <- workflowData$state_manager
  group <- grouping()
  entry <- proteomicsDiaBinding$norm$ruv_covariates
  state <- if (identical(settings$ruv_mode, "correction")) "ruv_corrected" else "ruv_covariates"
  held <- new.env(parent = emptyenv())
  at_press <- normRunStartState(workflowData)
  publish <- function(result) {
    prior_plot <- ggplot2::get_last_plot()
    on.exit(ggplot2::set_last_plot(prior_plot), add = TRUE)
    # Published before the tab's completion reads it (an argument would be a promise).
    # KIT-259 second correction (VAL-287; AUDIT-KIT-259-impl I04): one warning names the figures that could not be drawn.
    withProtNormFigureNotice({
      accepted <- withDIAStateScope(manager, function() entry$publish(manager, settings, held$result[c("value", "reference")],
        workflowData, normData, experimentPaths, ruvQc))
      finish(accepted)
    }, step = "RUV-III covariates step")
  }
  # KIT-306 (VAL-498): a failure of the request or the figures settles the marker by the head (`settleProtNormRuvRequest`); the
  # composite figure's failure, which comes after, is the caller's `failed` as before.
  stopped <- function(e) {
    settleProtNormRuvRequest(workflowData, TRUE)
    failed(e)
    # A failure after the covariates were saved moves the table: the finished later steps follow it. The normalisation
    # itself is done, so its mark stays and no notice asks for it again.
    if (!identical(normTableInUse(manager), at_press$table)) settleNormReplacedSteps(workflowData, at_press$status, "proteomics")
  }
  figures <- function() runner$run(list(protNormFiguresAction(held$result$value$adjusted,
    omicNormPlotAestheticsGetter(settings)(), deliver = publish)),
    done = function() if (is.function(composite) && isTRUE(shiny::isolate(normData$best_k) > 0)) composite(failed), failed = stopped)
  # GUI audit A111-01: the gate and the source are read when the action starts, so a click that waited behind a
  # correlation re-apply runs on that re-apply's result, as in process. The step's observer does not depend on the reads.
  runner$run(function() shiny::isolate({
    request <- withDIAStateScope(manager, function() {
      assertDIAExportReady(manager, allow_action = "ruv-covariates")
      list(source = diaRuvCovariatesSource(manager, normData),
        parameters = diaRuvCovariatesRequestParameters(workflowData$config_list, group, settings))
    })
    # KIT-266: an earlier run's markers of the RUV figures' placeholders go when the action starts (KIT-257 R1-01's reason).
    removeDiaLimpaRuvMarkers(experimentPaths)
    list(protNormManagedAction(entry$operation, request$parameters, request$source, state,
      function(result) held$result <- result))
  }), done = figures, failed = stopped)
  invisible(TRUE)
}

#' The mode the DIA with limpa completion notice follows (A4): the RUV design section's choice when it is on (none gives
#' `limpa_none`), else the tab's mode.
#' @noRd
protNormLimpaNoticeMode <- function(input, workflowData, settings) {
  mode <- tryCatch(protNormDiaRuvDesignMode(omicNormRuvDesignChoice(omicNormRuvInput(input, workflowData),
    omicNormRuvRunTable("proteomics", "DIA_LIMPA"), "proteomics")), error = function(e) NULL)
  mode <- mode %||% settings$ruv_mode %||% "covariates"
  # A repeated Run can leave the RUV-III result of the same data in place: then it has run.
  state <- tryCatch(workflowData$state_manager$current_state, error = function(e) NULL)
  if (!identical(mode, "skip") && isTRUE(state %in% c("ruv_covariates", "ruv_corrected"))) return("done")
  if (!identical(mode, "skip")) return(mode)
  if (protNormRuvFailed(workflowData)) "limpa_none_failed" else "limpa_none"
}

buildProtNormCompletionNotification <- function(ruvMode) {
  if (ruvMode == "done") {
    return("Normalisation stage ready (DIA with limpa). The RUV-III step has already run for these data.")
  }
  if (ruvMode == "covariates") {
    # KIT-345 (P05; DRAFT): RUV has not run at this step.
    return("Normalisation stage ready (DIA with limpa). RUV-III has not run yet: apply or skip the correlation filter, then press \"Compute RUV-III Covariates\".")
  }
  if (ruvMode == "correction") { # KIT-056
    return("Normalisation stage ready (DIA with limpa). The RUV-III correction has not run yet: apply or skip the correlation filter, then press \"Compute RUV-III Covariates\" to run the RUV-III correction of the quantified matrix.")
  }
  # A4: no RUV was chosen on the DIA with limpa tab; the Compute press only records the choice, except after a failed
  # RUV request (F-1), which only that press ends.
  if (ruvMode %in% c("limpa_none", "limpa_none_failed")) {
    failed <- ruvMode == "limpa_none_failed"
    return(paste0("Normalisation stage ready (DIA with limpa). '", protNormNoRuvLabel(), "' is chosen, so no RUV is computed. ",
      if (failed) paste0("The earlier RUV-III step did not run. Next: apply or skip the correlation filter, then press ",
        "\"Compute RUV-III Covariates\" to confirm your choice; the differential analysis needs it.")
      else paste0("Next: apply or skip the correlation filter; the differential analysis can follow. ",
        "Pressing \"Compute RUV-III Covariates\" is optional: it only records this choice.")))
  }
  if (ruvMode == "skip") {
    return("Normalisation completed (RUV skipped)! Next: apply or skip the correlation filter.")
  }

  "Normalisation and RUV correction completed! Next: apply or skip the correlation filter."
}

notifyProtNormNormalizationPrereqWarning <- function(
  currentState,
  showNotificationFn = shiny::showNotification,
  messageFn = message
) {
  messageFn(sprintf(
    "*** State '%s' is not valid for normalization. User needs to complete QC. ***",
    currentState
  ))
  showNotificationFn(
    "Please complete the Quality control filtering steps before accessing normalisation.",
    type = "warning",
    duration = 5
  )

  invisible(FALSE)
}

#' The table of the Quality control tab, as normalisation would read it (S-8: a step left out refuses nothing).
#' @return `ready`: whether it is a protein table (NA where it cannot be read, so that the tab's status decides);
#'   `missing`: the titles of the Quality control steps not applied to it.
#' @noRd
protNormQcTable <- function(manager) {
  unknown <- list(ready = NA, missing = character())
  if (!inherits(manager, "DIAStateAdapter")) return(unknown)
  # Each part is read on its own: a list that cannot be made never turns Run off. What failed is logged.
  read <- function(what, value, fun) tryCatch(withDIAStateScope(manager, fun), error = function(error) {
    logger::log_warn(logger::skip_formatter(sprintf("Normalisation could not read %s: %s", what, conditionMessage(error))))
    value
  })
  ready <- read("the Quality control table", NA, function() {
    state <- diaQcTableState(manager)
    if (identical(state, "initial")) return(FALSE)
    record <- readDIALineageRecord(manager, getDIAStateReference(manager, state))
    # an unreadable record comes back as NULL, which says nothing about the table
    if (is.null(record)) stop("its saved record could not be read")
    identical(record$class, "ProteinQuantitativeData")
  })
  missing <- if (isTRUE(ready)) read("the steps not applied", character(), function() {
    history <- diaStateHistory(manager)
    qcStepsNotApplied(history[seq_len(match(diaQcTableState(manager), history))], "proteomics", manager$workflow_type,
      qcSkippedSteps(manager))
  }) else character()
  list(ready = ready, missing = missing)
}

#' Why a table with a protein ID on two rows cannot be normalised (DRAFT wording, VAL-41).
#' @noRd
protNormDuplicateIdText <- function() {
  paste("The table holds the same protein ID on more than one row, so it cannot be normalised. Go to Quality control,",
    "run Duplicate Removal, then run the normalisation again.")
}

#' The error of R's matrix step for such a table, said in the user's words; any other error as it is.
#' @noRd
protNormDuplicateIdError <- function(error) {
  if (!grepl("duplicate 'row.names'", conditionMessage(error), fixed = TRUE)) return(error)
  rlang::error_cnd("prot_norm_duplicate_ids", message = protNormDuplicateIdText())
}

#' Before a run: the steps not applied and the two ways on; NULL when none is missing (DRAFT wording, VAL-41).
#' @noRd
protNormNotAppliedText <- function(missing) {
  if (!length(missing)) return(NULL)
  sprintf("Not applied: %s. Go back to Quality control, or run the normalisation without %s.",
    paste(missing, collapse = ", "), if (length(missing) == 1L) "it" else "them")
}

#' @noRd
notifyProtNormNotApplied <- function(text) shiny::showNotification(text, type = "warning", duration = 10)

handleProtNormPreQcGenerationError <- function(
  error,
  showNotificationFn = shiny::showNotification,
  messageFn = message
) {
  messageFn(paste("*** ERROR generating pre-normalization QC:", error$message))
  showNotificationFn(
    paste("Error generating pre-normalisation QC:", error$message),
    type = "error",
    duration = 10
  )

  invisible(FALSE)
}

runProtNormTabEntryWorkflow <- function(
  selectedTab,
  workflowData,
  normData,
  generatePreNormalizationQcFn,
  shouldAutoGeneratePreQcFn = shouldProtNormAutoGeneratePreQc,
  notifyInvalidStateFn = notifyProtNormNormalizationPrereqWarning,
  handlePreQcErrorFn = handleProtNormPreQcGenerationError,
  messageFn = message,
  dispatchFiguresFn = NULL
) {
  withDIAStateScope(getDIAActiveManager(), function() {
  if (is.null(selectedTab) || selectedTab != "normalization") {
    return(invisible(FALSE))
  }

  messageFn("=== NORMALIZATION TAB CLICKED ===")
  messageFn(sprintf(
    "workflow_data$state_manager is NULL: %s",
    is.null(workflowData$state_manager)
  ))

  if (is.null(workflowData$state_manager)) {
    messageFn("*** workflow_data$state_manager is NULL - cannot check state ***")
    return(invisible(FALSE))
  }

  current_state <- workflowData$state_manager$current_state

  messageFn(sprintf("Current state: '%s'", current_state))
  messageFn(sprintf("Target trigger state: 'protein_replicate_filtered'"))
  messageFn(sprintf("Pre-norm QC generated: %s", normData$pre_norm_qc_generated))

  if (!shouldAutoGeneratePreQcFn(
    selectedTab,
    current_state,
    normData$pre_norm_qc_generated
  )) {
    # KIT-101 F-10: the gate is also FALSE when the pre-normalisation QC was already generated, and on a route whose
    # last QC state is not a trigger state; neither means QC is incomplete, so warn only while it is.
    if (shouldAutoGeneratePreQcFn(selectedTab, current_state, FALSE) ||
        identical(workflowData$tab_status$quality_control, "complete")) {
      return(invisible(FALSE))
    }
    # KIT-116 F116-01: on DIA_LIMPA the protein QC's last state and the RUV covariates after it are reached only once
    # the QC has finished, so they need no status (a restored session, or the DA tab's load-session, may not have one).
    if (identical(workflowData$state_manager$workflow_type, "DIA_LIMPA") &&
        current_state %in% c("peptide_count_filtered", "ruv_covariates")) {
      return(invisible(FALSE))
    }
    # A protein table can be normalised as it is: the steps left out are named instead.
    table <- protNormQcTable(workflowData$state_manager)
    if (isTRUE(table$ready)) {
      text <- if (isTRUE(normData$normalization_complete)) {
        if (length(table$missing)) sprintf("Not applied in this analysis: %s.", paste(table$missing, collapse = ", "))
      } else protNormNotAppliedText(table$missing)
      if (!is.null(text)) notifyProtNormNotApplied(text)
      return(invisible(FALSE))
    }
    return(notifyInvalidStateFn(currentState = current_state))
  }

  messageFn("*** AUTO-TRIGGERING PRE-NORMALIZATION QC (chunk 24) ***")

  tryCatch({
    # KIT-122: on a managed session the worker saves the figures first and the generator runs in its delivery. The
    # QC is marked generated when dispatched, as the shared frame's pre-QC is, and unmarked if the worker fails; the
    # image slots are refreshed when the files exist (in process they are written before the slots first render).
    if (is.function(dispatchFiguresFn)) {
      normData$pre_norm_qc_generated <- TRUE
      dispatched <- dispatchFiguresFn(
        sources = function(manager) list(resolveProtNormQcStateObject(manager, messageFn = messageFn)$currentS4),
        then = function() {
          generatePreNormalizationQcFn()
          normData$plot_refresh_trigger <- normData$plot_refresh_trigger + 1
        },
        failed = function(e) {
          normData$pre_norm_qc_generated <- FALSE
          handlePreQcErrorFn(error = e)
        })
      if (!isFALSE(dispatched)) return(TRUE)
    }
    generatePreNormalizationQcFn()
    normData$pre_norm_qc_generated <- TRUE

    messageFn("*** PRE-NORMALIZATION QC COMPLETED SUCCESSFULLY ***")
    messageFn(sprintf("State is '%s' and PCA already generated. skipping.", current_state))

    TRUE
  }, error = function(e) {
    handlePreQcErrorFn(error = e)
  })
  })
}

handleProtNormNormalizationError <- function(
  error,
  showNotificationFn = shiny::showNotification,
  messageFn = message
) {
  messageFn(paste("Error in normalization workflow:", error$message))
  showNotificationFn(
    paste("Error in normalisation:", omicNormRuvControlListHint(cli::ansi_strip(conditionMessage(error)))),
    type = "error",
    duration = 10
  )

  invisible(FALSE)
}

# The plain settings the reference normalisation declaration reads (KIT-004): the module edge is the
# only place GUI inputs are read.
resolveProtNormReferenceSettings <- function(input) {
  fields <- c("norm_method", "ruv_mode", "auto_percentage_min", "auto_percentage_max",
    "separation_metric", "k_penalty_weight", "adaptive_k_penalty", "ruv_percentage", "ruv_k",
    "color_variable", "shape_variable")
  stats::setNames(lapply(fields, function(field) input[[field]]), fields)
}

runProtNormNormalizationWorkflow <- function(
  input,
  workflowData,
  normData,
  experimentPaths,
  omicType,
  experimentLabel,
  generatePostNormalizationQcFn,
  generateRuvCorrectedQcFn,
  getRuvGroupingVariableFn,
  buildCompletionNotificationFn = buildProtNormCompletionNotification,
  showNotificationFn = shiny::showNotification,
  handleErrorFn = handleProtNormNormalizationError,
  messageFn = message,
  generatePreNormalizationQcFn = NULL
) {
  # AUDIT-KIT-257-impl I05: a run that stopped after removing its earlier files says so in its error notice.
  fail <- function(e) {
    e <- protNormDuplicateIdError(e)
    handleErrorFn(error = protNormRemovedFilesNotice(e))
    forgetProtNormReplacedResult(workflowData, normData)
    if (!isTRUE(shiny::isolate(normData$normalization_complete))) {
      normData$run_unfinished <- TRUE
      # the notice's own text, which the page keeps after the notice has gone
      normData$run_reason <- omicNormRuvControlListHint(cli::ansi_strip(conditionMessage(protNormRemovedFilesNotice(e))))
    }
  }
  return(tryCatch({
    normData$run_reason <- NULL
    settings <- resolveProtNormReferenceSettings(input)
    if (identical(workflowData$state_manager$workflow_type, "DIA_LIMPA")) {
      # G1-06: the results made from an undone table leave the history first.
      withDIAStateScope(workflowData$state_manager, function()
        returnDIALimpaToQcTable(workflowData$state_manager, normData))
      # KIT-182 (VAL-91 D1): a table to which quality control was applied after normalisation (a session saved before
      # the fix) is not designated.
      withDIAStateScope(workflowData$state_manager, function()
        assertDIALimpaDesignationNotNormalised(workflowData$state_manager, normData))
      # KIT-041: the route's normalisation ran in the protein QC stage; RUV covariates follow the correlation step.
      # KIT-259 (B2): after the completion notice, one warning names the figures that could not be drawn.
      # KIT-266 (VAL-308): in process, a press that designates the head also draws the left column from the DPC-Quant state
      # (`pre`) and builds the two-column combined figure (`build`); managed, the dispatcher does both as actions of its own.
      pass_through <- function(pre = FALSE, build = FALSE) withProtNormFigureNotice({
        manager <- workflowData$state_manager
        designates <- withDIAStateScope(manager, function()
          identical(diaLimpaPassThroughSource(manager, normData)$entity_id, getDIAStateReference(manager)$entity_id))
        if (pre && designates && is.function(generatePreNormalizationQcFn))
          drawDiaLimpaPreNormalisationFigures(manager, normData, generatePreNormalizationQcFn)
        completed <- runDIAReferenceLimpaNormalisationPassThrough(settings, workflowData, normData, generatePostNormalizationQcFn)
        if (build && designates) buildDiaLimpaCombinedQcFigure(experimentPaths, omicType, "skip", manager)
        showNotificationFn(buildCompletionNotificationFn(protNormLimpaNoticeMode(input, workflowData, settings)), type = "message", duration = 10)
        forgetProtNormReplacedResult(workflowData, normData)
        completed
      }, showNotificationFn)
      # KIT-122: on a managed session the worker saves the source's QC figures before the pass-through draws them.
      runner <- workflowOmicsManagedActions("proteomics")
      if (is.null(runner)) {
        # KIT-257 (VAL-250): the earlier run's own files go after the route's refusals, before the pass-through (whose
        # definition is pinned, test-prot-norm-core.R); managed, the dispatched action removes them when it starts.
        removed <- withDIAStateScope(workflowData$state_manager, function() {
          manager <- workflowData$state_manager
          assertDIAExportReady(manager, allow_action = "normalization")
          # AUDIT-KIT-257-impl I01 (KIT-244 I07): only a press that designates the head makes the earlier correlation's
          # table and RUV figures stale; pressed again on the tab's correlation or RUV result, the pass-through keeps the
          # input it designated before (P-35, KIT-244), so that result and its files stay current.
          if (identical(diaLimpaPassThroughSource(manager, normData)$entity_id, getDIAStateReference(manager)$entity_id))
            removeProtNormOwnFiles(experimentPaths, "normalization")
        })
        return(withProtNormRemovedFiles(removed, pass_through(pre = TRUE, build = TRUE)))
      }
      omicNormRunBegins(runner)
      return(dispatchProtNormPassThrough(runner, settings, workflowData, normData, pass_through, fail, experimentPaths,
        preQc = generatePreNormalizationQcFn, composite = function() protNormLimpaCompositeAction(workflowData$state_manager,
          normData, experimentPaths, omicType, omicNormPlotAestheticsGetter(settings), mode = "skip")))
    }
    # KIT-182: the request runs synchronously here on both paths; when the run reads another table than the previous
    # run, its classed message is shown as the tab's notice.
    withCallingHandlers({
      # KIT-129 fourth pass item 2: with the gate on, the RUV design section's choice (the classic routes' table).
      route <- workflowData$state_manager$workflow_type
      normData$ruv_run_inputs <- omicNormRuvInputValues(input) # kept by a session (VAL-1254)
      choice <- omicNormRuvDesignChoice(omicNormRuvInput(input, workflowData), omicNormRuvRunTable("proteomics", route), "proteomics")
      settings <- applyProtNormRuvDesign(settings, choice)
      # KIT-174 (a), VAL-29: the RUV grouping warning, once the mode and the design are known.
      omicNormWarnRuvGrouping(workflowData, getRuvGroupingVariableFn(), settings$ruv_mode,
        choice$ruv_design, classic = TRUE, showNotificationFn = showNotificationFn,
        technical = omicNormRuvHeadTechnicalReplicates(workflowData$state_manager))
      recordProtNormMethod(workflowData, settings$norm_method)
      status_at_press <- shiny::isolate(workflowData$tab_status)
      finish <- function(completed) {
        finishProtNormNormalization(completed, settings, workflowData, normData, buildCompletionNotificationFn,
          showNotificationFn, messageFn, status_before = status_at_press)
        forgetProtNormReplacedResult(workflowData, normData)
        omicNormRunEnds(runner)
        completed
      }
      # KIT-111 D3: on a managed session the declaration runs on the worker and the delivery finishes the tab.
      runner <- workflowOmicsManagedActions("proteomics")
      if (!is.null(runner)) {
        omicNormRunBegins(runner)
        dispatchProtNormNormalization(runner, settings, workflowData, normData, experimentPaths, omicType, experimentLabel,
          generatePostNormalizationQcFn, generateRuvCorrectedQcFn, getRuvGroupingVariableFn, finish, fail,
          preQc = generatePreNormalizationQcFn)
      } else
        # KIT-259 (B2): after the completion notice, one warning names the figures that could not be drawn.
        withProtNormFigureNotice(finish(runDIAReferenceNormalization(settings, workflowData, normData, experimentPaths,
          omicType, experimentLabel, generatePostNormalizationQcFn, generateRuvCorrectedQcFn,
          getRuvGroupingVariableFn, pre_qc = generatePreNormalizationQcFn)), showNotificationFn)
    }, prot_norm_input_current = function(condition) {
      showNotificationFn(conditionMessage(condition), type = "message", duration = 10)
      invokeRestart("muffleMessage")
    })
  }, error = fail))
}

#' What the tab holds after a run, finished or not, follows the history: a filter the history no longer holds is not
#' applied, and a tab whose history holds no normalised table does not say it is normalised. A limpa press on the
#' filtered table keeps both, as it keeps the table.
#' @noRd
forgetProtNormReplacedResult <- function(workflowData, normData) {
  manager <- shiny::isolate(workflowData$state_manager)
  if (!inherits(manager, "DIAStateAdapter")) return(invisible(NULL))
  history <- diaStateHistory(manager)
  if (!"correlation_filtered" %in% history) clearOmicNormCorrelation(normData)
  # DIA with limpa saves no "normalized" state: its run designates the table it read, and that table being still the
  # one in use is what shows that the run's result is there.
  designated <- function() {
    source <- shiny::isolate(normData$normalization_input_reference)
    identical(manager$workflow_type, "DIA_LIMPA") && isSavedWorkflowReference(source) &&
      identical(getWorkflowStateReference(manager)$entity_id, source$entity_id)
  }
  if (!any(c("normalized", "ruv_corrected", "ruv_covariates", "correlation_filtered") %in% history) && !designated()) {
    if (isTRUE(shiny::isolate(normData$normalization_complete))) normData$run_unfinished <- TRUE
    normData$normalization_complete <- normData$ruv_complete <- FALSE
  }
  invisible(NULL)
}

#' The normalisation's completion on the tab, after the runner or the managed delivery: the RUV audit trail (unless
#' skipped) and the completion notice.
#' @param completed The publication half's value.
#' @return `completed`.
#' @noRd
finishProtNormNormalization <- function(completed, settings, workflowData, normData, buildCompletionNotificationFn,
                                        showNotificationFn, messageFn,
                                        status_before = shiny::isolate(workflowData$tab_status)) {
  force(status_before)
  if (isTRUE(completed) && !identical(settings$ruv_mode, "skip")) {
    updateProtNormRuvAuditTrail(
      ruvK = normData$best_k,
      controlGenesIndex = normData$control_genes_index,
      percentageAsNegCtrl = if (identical(settings$ruv_mode, "automatic"))
        normData$ruv_optimization_result$best_percentage else settings$ruv_percentage,
      modeLabel = settings$ruv_mode,
      workflowData = workflowData,
      messageFn = messageFn
    )
  }
  # the filter's summary may now be of a table that is no longer in use (`protNormFrameServer` looks)
  if (isTRUE(completed)) normData$normalisation_runs <- (shiny::isolate(normData$normalisation_runs) %||% 0L) + 1L
  showNotificationFn(buildCompletionNotificationFn(settings$ruv_mode), type = "message", duration = 10)
  # KIT-242 Part C (VAL-373 Q-C): a sample with no value was removed from the design; the tab names it.
  removed <- shiny::isolate(normData$samples_removed)
  if (isTRUE(completed) && length(removed)) {
    text <- sprintf("Warning: samples %s have no value and were removed from the design.", paste(removed, collapse = ", "))
    messageFn(text)
    showNotificationFn(text, type = "warning", duration = 10)
  }
  warnProtNormScaleNegativeLogs(completed, settings, workflowData, normData, showNotificationFn, messageFn)
  settleNormReplacedSteps(workflowData, status_before, "proteomics")
  completed
}

#' KIT-177 D6: `scale` divides each sample by the median of its absolute log2 values, so on plain log2 values below 0
#' its result depends on the table's unit. When `scale` ran and the normalisation's input protein table holds log2
#' values below 0: one step-log line and one warning notification with their count. `scale` itself is unchanged.
#' @return The count, invisibly (NA when not counted).
#' @noRd
warnProtNormScaleNegativeLogs <- function(completed, settings, workflowData, normData, showNotificationFn, messageFn) {
  if (!isTRUE(completed) || !identical(settings$norm_method, "scale")) return(invisible(NA_integer_))
  manager <- shiny::isolate(workflowData$state_manager)
  reference <- shiny::isolate(normData$normalization_input_reference)
  if (is.null(manager) || is.null(reference)) return(invisible(NA_integer_))
  count <- withDIAStateScope(manager, function() {
    object <- readDIAReferenceProteinObject(manager, reference)
    table <- object@protein_quant_table
    values <- table[setdiff(names(table), object@protein_id_column)]
    sum(vapply(values, function(x) if (is.numeric(x)) sum(x < 0, na.rm = TRUE) else 0L, integer(1)))
  })
  if (count > 0L) {
    texts <- omicGuiProtLog2Texts()
    messageFn(sprintf(texts[["scale_log"]], count))
    showNotificationFn(sprintf(texts[["scale_warning"]], count), type = "warning", duration = NULL)
  }
  invisible(count)
}

#' The managed normalisation (KIT-111 D3): the gate and the request (`diaNormalizationRequest`, which records the
#' source) in the controller, `normalization-ruv` on the worker on that source, then the publication half and `finish`.
#' KIT-122: between the two, the worker saves the stage figures the publication half draws: the normalised state's and,
#' unless RUV was skipped, the final's; then it builds the composite QC figure from them and saves its files, which the
#' publication half writes (`writeDIACompositeFigureFiles`).
#' @param postQc,ruvQc,grouping The module's QC callbacks and grouping function.
#' @param finish `function(completed)`; `failed` `function(error)`.
#' @param preQc KIT-182 (F-e): the tab's pre-normalisation figure generator. When the request's source differs from the
#'   table the figures were drawn from (`redraw_pre`), the actions start with the source's figures, whose delivery calls
#'   it; NULL dispatches no such action, as before.
#' @return TRUE, invisibly, once dispatched.
#' @noRd
dispatchProtNormNormalization <- function(runner, settings, workflowData, normData, experimentPaths, omicType,
                                          experimentLabel, postQc, ruvQc, grouping, finish, failed, preQc = NULL) {
  manager <- workflowData$state_manager
  request <- withDIAStateScope(manager, function() {
    assertDIAExportReady(manager, allow_action = "normalization")
    diaNormalizationRequest(manager, settings, normData, grouping())
  })
  entry <- proteomicsDiaBinding$norm$run
  state <- if (identical(settings$ruv_mode, "skip")) "normalized" else "ruv_corrected"
  held <- new.env(parent = emptyenv())
  at_press <- normRunStartState(workflowData)
  # AUDIT-KIT-257-impl I05: a failure after the removal carries the removed files, for the tab's notice. The table is
  # saved before its figures are drawn, so a later failure leaves it in use: the finished later steps follow it.
  stopped <- function(error) {
    failed(protNormTagRemovedFiles(error, held$removed))
    settleNormFailedSteps(workflowData, at_press)
  }
  publish <- function(result) {
    prior_plot <- ggplot2::get_last_plot()
    on.exit(ggplot2::set_last_plot(prior_plot), add = TRUE)
    # KIT-259 (B2): after the completion notice, one warning names the figures that could not be drawn.
    withProtNormFigureNotice({
      completed <- withDIAStateScope(manager, function() entry$publish(manager, settings, held$result[c("value", "reference")],
        workflowData, normData, experimentPaths, omicType, experimentLabel, postQc, ruvQc))
      finish(completed)
    })
  }
  figures <- function() {
    saved <- held$result$value
    aesthetics <- omicNormPlotAestheticsGetter(settings)()
    sources <- c(list(saved$normalized), if (!identical(settings$ruv_mode, "skip")) list(saved$final))
    composite <- protNormFiguresAction(saved$final, aesthetics, "composite", publish,
      list(product = held$result$reference$entity_id, ruv_mode = settings$ruv_mode))
    runner$run(c(protNormFiguresActions(sources, aesthetics, function(result) invisible(NULL)), list(composite)),
      failed = stopped)
  }
  actions <- list(protNormManagedAction(entry$operation, request$parameters, request$source, state,
    function(result) held$result <- result))
  if (isTRUE(request$redraw_pre) && is.function(preQc)) actions <- c(list(protNormFiguresAction(request$source,
    # KIT-259 second correction (VAL-287; AUDIT-KIT-259-impl I04): a redrawn figure that could not be drawn is named now.
    omicNormPlotAestheticsGetter(settings)(), deliver = function(result) withProtNormFigureNotice(preQc(), step = NULL))), actions)
  # KIT-257 (VAL-250, R1-01): the earlier run's own files are removed when the actions start, not at the click: a click
  # that waited behind another action (a correlation still publishing its table) removes what that action wrote.
  runner$run(function() {
    held$removed <- removeProtNormOwnFiles(experimentPaths, "normalization")
    actions
  }, done = figures, failed = stopped)
  invisible(TRUE)
}

#' The correlation workflow's completion with KIT-276's flag (the head before the filter was a RUV state): passed only when
#' TRUE, so a completion that does not know it is called as before; then the RUV run's project file goes.
#' @param completeFn The completion (`completeProtNormCorrelationWorkflow` or an injected one).
#' @param ruvRemoved TRUE when the head before the filter was a RUV state.
#' @param experimentPaths The omic's project paths.
#' @param arguments The completion's named arguments.
#' @noRd
completeProtNormCorrelationAndCleanUp <- function(completeFn, ruvRemoved, experimentPaths, arguments) {
  value <- do.call(completeFn, c(arguments, if (isTRUE(ruvRemoved)) list(ruvRemoved = TRUE)))
  if (isTRUE(ruvRemoved)) removeProtNormLeftoverRuvResults(experimentPaths)
  invisible(value)
}

runProtNormApplyCorrelationObserver <- function(
  input,
  output,
  workflowData,
  normData,
  experimentPaths,
  omicType,
  experimentLabel,
  getRuvGroupingVariableFn,
  getPlotAestheticsFn,
  checkMemoryUsageFn,
  resolveCorrelationInputObjectFn = resolveProtNormCorrelationInputObject,
  runApplyCorrelationWorkflowFn = runProtNormApplyCorrelationWorkflow,
  completeCorrelationWorkflowFn = completeProtNormCorrelationWorkflow,
  handleCorrelationErrorFn = handleProtNormCorrelationError,
  messageFn = message,
  generateRuvCorrectedQcFn = NULL
) {
  if (workflowPressRefused(own = "pearson|correlation")) return(invisible(FALSE))
  at_press <- normRunStartState(workflowData)
  finished <- FALSE
  # A filter that moved the table and then failed sets the finished later steps back, as for lipids and metabolites;
  # before the tab took the result, the filter is also to be done again.
  # The samples the filter would remove, and the question before a whole group is lost (nothing is changed by then).
  normData$correlation_removal <- NULL
  normData$correlation_ask <- function(removal, threshold) {
    normData$correlation_removal <- removal
    if (!omicsCorrelationGroupAllowed(normData, removal, threshold)) {
      rlang::abort("The correlation filter would remove a whole group, so it asked first.",
        class = c("omics_correlation_group_loss", "omics_correlation_empty"), removal = removal, threshold = threshold)
    }
  }
  page <- shiny::getDefaultReactiveDomain()
  failed <- function(e) {
    if (inherits(e, "omics_correlation_group_loss")) {
      return(shiny::showModal(omicsCorrelationGroupModal(e$removal, e$threshold, page$ns), session = page))
    }
    normData$correlation_confirmed <- NULL # an unused "Apply anyway" does not answer a later press
    handleCorrelationErrorFn(error = protNormRemovedFilesNotice(e),
      logPrefix = "Error in correlation filtering:", notificationPrefix = "Error in correlation filtering:")
    settleNormFailedSteps(workflowData, at_press, "correlation")
    if (!finished) settleProtNormStoppedFilter(workflowData, normData, output, at_press)
  }
  # KIT-111 D3: on a managed session the pairs and the selection run on the worker and the delivery finishes the tab.
  runner <- workflowOmicsManagedActions("proteomics")
  threshold <- input$min_pearson_correlation_threshold
  # KIT-276: `ruv_removed` is the head read before the filter ran (`held$rebuild` of the dispatcher); the completion gets the
  # flag only when it is TRUE, so a completion without it is called as before.
  if (!is.null(runner)) return(tryCatch(dispatchProtNormCorrelation(runner, workflowData, normData, experimentPaths,
    threshold, omicType, experimentLabel, getRuvGroupingVariableFn, getPlotAestheticsFn,
    function(final, ruv_removed = FALSE) {
      completeProtNormCorrelationAndCleanUp(completeCorrelationWorkflowFn, ruv_removed, experimentPaths, list(
        finalS4ForDe = final,
        workflowData = workflowData,
        output = output,
        normData = normData,
        correlationThreshold = threshold,
        skipped = FALSE,
        successNotification = "Correlation filtering completed! Ready for differential abundance analysis.",
        completionMessage = "Correlation workflow completed",
        messagePrefix = "Correlation"
      ))
      finished <<- TRUE
    }, failed, composite = function(composeFailed) dispatchProtNormLimpaComposite(runner, workflowData, normData,
      experimentPaths, omicType, getPlotAestheticsFn, composeFailed)), error = failed))
  return(tryCatch(withDIAStateScope(getDIAActiveManager(), function() {
    # KIT-266 (VAL-308): on the DIA with limpa route a filter applied again after a RUV step leaves no RUV result behind it, so
    # the combined figure is rebuilt with two columns (the head is read before the correlation runs).
    rebuild <- protNormLimpaRebuildAtCorrelation(workflowData$state_manager)
    final <- runDIAReferenceCorrelation(workflowData, normData, experimentPaths,
      input$min_pearson_correlation_threshold, FALSE, omicType, experimentLabel, getRuvGroupingVariableFn, getPlotAestheticsFn)
    completeProtNormCorrelationAndCleanUp(completeCorrelationWorkflowFn, rebuild, experimentPaths, list(
      finalS4ForDe = final,
      workflowData = workflowData,
      output = output,
      normData = normData,
      correlationThreshold = input$min_pearson_correlation_threshold,
      skipped = FALSE,
      successNotification = "Correlation filtering completed! Ready for differential abundance analysis.",
      completionMessage = "Correlation workflow completed",
      messagePrefix = "Correlation"
    ))
    finished <<- TRUE
    if (rebuild) buildDiaLimpaCombinedQcFigure(experimentPaths, omicType, "skip", workflowData$state_manager)
    # KIT-041/053: on the DIA_LIMPA route the RUV-III covariates are the tab's own action after the filter
    # (`apply_ruv_covariates`), the script's order; nothing runs here.
    final
  }), error = failed))
}

#' The managed correlation filter (KIT-111 D3): the gate and the source (the normalisation's final, as
#' `runDIAReferenceCorrelation` reads it), then `pearson-pairs` and `pearson-selection` on that source on the worker, the
#' selection naming the pairs product; then the publication half and `finish`.
#' @param threshold The filter's threshold.
#' @param grouping,aesthetics The module's grouping and aesthetics functions.
#' @param finish `function(final)`; `failed` `function(error)`. KIT-276: `finish(final, ruv_removed = TRUE)` when the head read
#'   before the pairs started was a RUV state.
#' @param composite KIT-266: `function(failed)`, which dispatches the DIA with limpa combined QC figure's action; run from
#'   this run's `done` when the head, read before the pairs start, was a RUV state (the figure is rebuilt with two columns).
#' @return TRUE, invisibly, once dispatched.
#' @noRd
dispatchProtNormCorrelation <- function(runner, workflowData, normData, experimentPaths, threshold, omicType,
                                        experimentLabel, grouping, aesthetics, finish, failed, composite = NULL) {
  manager <- workflowData$state_manager
  group <- grouping()
  entry <- proteomicsDiaBinding$norm$correlation
  held <- new.env(parent = emptyenv())
  remove <- function() if (is.null(held$removed)) held$removed <- removeProtNormOwnFiles(experimentPaths, "correlation")
  stopped <- function(error) {
    # A failure of the pairs themselves still removes the earlier table; a refused threshold removes nothing.
    if (!is.null(held$source) && !omicsCorrelationRefused(error)) error <- tryCatch({
      remove()
      error
    }, error = function(e) e)
    failed(protNormTagRemovedFiles(error, held$removed))
  }
  # KIT-122: after the selection the worker saves the PCA product of its checkpoint, which the publication half draws.
  figures <- function() runner$run(list(protNormFiguresAction(held$final, aesthetics(), "final_pca", function(result) {
    run <- list(pairs = held$pairs$reference, final = held$final)
    final <- withDIAStateScope(manager, function() entry$publish(manager, run, workflowData, normData, experimentPaths,
      threshold, FALSE, omicType, experimentLabel, aesthetics))
    # KIT-276: the head read before the pairs started (S06) goes to the completion; a `finish` that does not know it is
    # called as before.
    if (isTRUE(held$rebuild)) finish(final, ruv_removed = TRUE) else finish(final)
  })), done = function() if (isTRUE(held$rebuild) && is.function(composite)) composite(stopped), failed = stopped)
  # KIT-257 (VAL-250): the earlier results table (either name) goes before the selection commits; a threshold that would
  # leave no sample is refused first.
  # A refusal is told here, once: this runs as the pairs are delivered, where an error would also be reported as the step's.
  select <- function() {
    error <- tryCatch(shiny::isolate({
      withDIAStateScope(manager, function() diaCorrelationAssertSamples(manager, held$source, held$pairs$value, threshold,
        normData$correlation_ask))
      remove()
      NULL
    }), error = function(e) e)
    if (!is.null(error)) return(stopped(error))
    runner$run(list(protNormManagedAction(entry$selection,
      list(pairs = held$pairs$reference$entity_id, threshold = threshold), held$source, "correlation_filtered",
      function(result) held$final <- result$value)), done = figures, failed = stopped)
  }
  # GUI audit A111-01: the gate and the source are read when the pairs start, so a click that waited behind a
  # normalisation re-run runs on that re-run's final, as in process. The step's observer does not depend on the reads.
  runner$run(function() shiny::isolate({
    held$source <- withDIAStateScope(manager, function() {
      assertDIAExportReady(manager, allow_action = "correlation")
      source <- diaCorrelationSource(manager, normData)
      # KIT-266: the head before the correlation runs decides whether the combined figure is rebuilt (S06).
      held$rebuild <- protNormLimpaRebuildAtCorrelation(manager)
      readDIAStateMetadata(manager, source)
      source
    })
    list(protNormManagedAction(entry$pairs, diaPearsonPairsParameters(group), held$source, NULL,
      function(result) held$pairs <- result))
  }), done = select, failed = stopped)
  invisible(TRUE)
}

#' A correlation filter or Skip that stopped after the table had moved: the tab's last result was made from another
#' table, so the step is to be done again (RUV-III covariates and the export refuse with their own texts) and the
#' Normalisation mark is not done. The tab's summaries no longer describe the earlier filter (DRAFT wording).
#' @param output The tab's outputs.
#' @param before `normRunStartState()` of the press.
#' @noRd
settleProtNormStoppedFilter <- function(workflowData, normData, output, before) {
  table <- normTableInUse(shiny::isolate(workflowData$state_manager))
  if (is.null(table) || identical(table, before$table)) return(invisible(NULL))
  normData$correlation_filtering_complete <- FALSE
  status <- shiny::isolate(workflowData$tab_status)
  status$normalization <- "pending"
  workflowData$tab_status <- status
  output$correlation_filter_summary <- shiny::renderText("The correlation filter did not finish. Apply or skip it again.")
  normData$correlation_listed <- NULL
  if (identical(shiny::isolate(workflowData$state_manager)$workflow_type, "DIA_LIMPA"))
    output$ruv_covariates_summary <- shiny::renderText("")
  invisible(NULL)
}

runProtNormSkipCorrelationObserver <- function(
  output,
  workflowData,
  normData,
  experimentPaths,
  omicType,
  experimentLabel,
  getPlotAestheticsFn,
  checkMemoryUsageFn,
  resolveCorrelationInputObjectFn = resolveProtNormCorrelationInputObject,
  runSkipCorrelationWorkflowFn = runProtNormSkipCorrelationWorkflow,
  completeCorrelationWorkflowFn = completeProtNormCorrelationWorkflow,
  handleCorrelationErrorFn = handleProtNormCorrelationError,
  messageFn = message,
  input = NULL,
  getRuvGroupingVariableFn = NULL,
  generateRuvCorrectedQcFn = NULL
) {
  if (workflowPressRefused()) return(invisible(FALSE))
  # KIT-266 (VAL-308): the DIA with limpa combined figure is rebuilt with two columns when the filter leaves a RUV result
  # behind it (the head is read before the correlation runs). This observer runs in process even on a managed session, so
  # with a runner the rebuild is dispatched after the state scope has closed, never inside it (S07).
  rebuild <- completed <- FALSE
  runner <- workflowOmicsManagedActions("proteomics")
  at_press <- normRunStartState(workflowData)
  failed <- function(e) {
    handleCorrelationErrorFn(error = protNormRemovedFilesNotice(e),
      logPrefix = "Error in correlation filtering:", notificationPrefix = "Error in correlation filtering:")
    if (completed) return(invisible(NULL))
    settleNormFailedSteps(workflowData, at_press, "correlation")
    settleProtNormStoppedFilter(workflowData, normData, output, at_press)
  }
  value <- tryCatch(withDIAStateScope(getDIAActiveManager(), function() {
    rebuild <<- protNormLimpaRebuildAtCorrelation(workflowData$state_manager)
    final <- runDIAReferenceCorrelation(workflowData, normData, experimentPaths,
      0, TRUE, omicType, experimentLabel, function() NULL, getPlotAestheticsFn)
    completeProtNormCorrelationAndCleanUp(completeCorrelationWorkflowFn, rebuild, experimentPaths, list(
      finalS4ForDe = final,
      workflowData = workflowData,
      output = output,
      normData = normData,
      correlationThreshold = 0,
      skipped = TRUE,
      successNotification = "Correlation filtering skipped! Ready for differential abundance analysis.",
      completionMessage = "Correlation workflow completed",
      messagePrefix = "Correlation"
    ))
    completed <<- TRUE
    if (rebuild && is.null(runner)) buildDiaLimpaCombinedQcFigure(experimentPaths, omicType, "skip", workflowData$state_manager)
    # KIT-041/053: the RUV-III covariates follow the (skipped) filter through the tab's own action.
    final
  }), error = failed)
  if (completed && rebuild && !is.null(runner)) tryCatch(dispatchProtNormLimpaComposite(runner, workflowData,
    normData, experimentPaths, omicType, getPlotAestheticsFn, failed), error = failed)
  value
}

#' Whether the session draws a real page (a test's mock session draws none).
#' @noRd
drawsPage <- function(session) !is.null(session) && inherits(session$rootScope(), "ShinySession")

#' Say on the page, under an Export button, why nothing was exported: the line stays until `blocked()` turns FALSE.
#' @param button The button's input id in the calling module.
#' @param text The sentence.
#' @param blocked A reactive condition: whether the export is still not possible.
#' @param session The module's session.
#' @return TRUE when the line was placed, FALSE where there is no page.
#' @noRd
showExportBlockedLine <- function(button, text, blocked, session = shiny::getDefaultReactiveDomain()) {
  if (!length(button) || !nzchar(button) || !drawsPage(session)) return(FALSE) # no target: the caller's notice says it
  line <- paste0(button, "_blocked")
  shiny::removeUI(selector = paste0("#", session$ns(line)), immediate = TRUE, session = session)
  shiny::insertUI(selector = paste0("#", session$ns(button)), where = "afterEnd",
    ui = shiny::uiOutput(session$ns(line)), immediate = TRUE, session = session)
  # Once the export is possible the line is gone for good: only a new press sets it again.
  slot <- session$ns(line)
  if (!is.null(session$userData[[slot]])) session$userData[[slot]]$destroy()
  standing <- shiny::reactiveVal(TRUE)
  session$userData[[slot]] <- shiny::observe(if (!blocked()) {
    standing(FALSE)
    session$userData[[slot]]$destroy()
  }, domain = session)
  session$output[[line]] <- shiny::renderUI(if (standing() && blocked())
    shiny::tags$p(class = "text-warning", role = "status", text))
  TRUE
}

notifyProtNormExportSessionPrereqWarning <- function(
  showNotificationFn = shiny::showNotification,
  messageFn = message
) {
  messageFn("Export skipped because correlation filtering is not complete.")
  showNotificationFn(
    "Please complete correlation filtering before exporting session data.",
    type = "warning",
    duration = 5
  )

  invisible(FALSE)
}

runProtNormExportObserver <- function(
  input,
  workflowData,
  normData,
  experimentPaths,
  canExportFilteredSessionFn = canProtNormExportFilteredSession,
  notifyExportPrereqFn = notifyProtNormExportSessionPrereqWarning,
  resolveExportSourceDirFn = resolveProtNormExportSourceDir,
  runExportSessionWorkflowFn = runProtNormExportSessionWorkflow,
  handleExportErrorFn = handleProtNormExportError,
  showNotificationFn = shiny::showNotification,
  messageFn = message
) {
  withDIAStateScope(getDIAActiveManager(), function() {
  messageFn("=== EXPORT FILTERED SESSION BUTTON CLICKED ===")

  if (!canExportFilteredSessionFn(
    correlationFilteringComplete = normData$correlation_filtering_complete,
    correlationFilteredObj = getDIAOwnedInput(normData, "correlation_filtered_obj")
  )) {
    shown <- !isTRUE(normData$correlation_filtering_complete) && showExportBlockedLine("export_filtered_session",
      paste("Nothing was exported, because the correlation filter has not been applied or skipped in this window (also after",
        "a project is opened again). Run the normalisation if needed, then press 'Apply Correlation Filter' or 'Skip the",
        "correlation filter (keep all samples)', then export."),
      function() !isTRUE(normData$correlation_filtering_complete))
    if (shown) {
      messageFn("Export skipped because correlation filtering is not complete.")
      return(invisible(FALSE))
    }
    return(notifyExportPrereqFn())
  }
  # KIT-306 (VAL-498, AUDIT-KIT-306 F02): no session is written while a failed RUV request stands; restoring it would clear the marker.
  if (protNormRuvFailed(workflowData)) {
    showNotificationFn(protNormRuvFailedTexts()$export, type = "error", duration = 10)
    return(invisible(FALSE))
  }

  tryCatch({
    # KIT-206: refused, before anything is written or left pending, when the current table is not the tab's last
    # result. Here and not in the workflow: KIT-182's F1 (h) exports a stale head through the workflow on purpose.
    assertProtNormExportHeadCurrent(if (is.list(workflowData) || is.environment(workflowData))
      workflowData$state_manager, normData$correlation_filtered_obj)
    source_dir <- resolveExportSourceDirFn(experimentPaths)

    export_result <- runExportSessionWorkflowFn(
      workflowData = workflowData,
      normData = normData,
      input = input,
      sourceDir = source_dir
    )

    markSessionExported(workflowData)
    normData$session_saved <- export_result$exportArtifacts$sessionFilepath
    # Stays on the page until closed: it says where the one file that reopens the analysis is.
    showNotificationFn(
      sprintf(
        paste("Filtered session data exported successfully!\nSaved as: %s\nIn the folder %s; to continue later, open",
          "this project and press 'Load Filtered Session' on the Differential abundance tab."),
        export_result$exportArtifacts$sessionFilename,
        dirname(export_result$exportArtifacts$sessionFilepath %||%
          file.path(source_dir, export_result$exportArtifacts$sessionFilename))
      ),
      type = "message",
      duration = NULL
    )

    messageFn("=== EXPORT FILTERED SESSION COMPLETED SUCCESSFULLY ===")

    export_result
  }, error = function(e) {
    handleExportErrorFn(e)
  })
  })
}

runProtNormResetObserver <- function(
  workflowData,
  normData,
  output,
  runResetWorkflowFn = runProtNormResetWorkflow,
  handleResetErrorFn = handleProtNormResetError,
  messageFn = message
) {
  if (workflowPressRefused()) return(invisible(FALSE))
  withDIAStateScope(getDIAActiveManager(), function() {
  messageFn("Resetting normalization...")

  tryCatch({
    runResetWorkflowFn(
      workflowData = workflowData,
      normData = normData,
      output = output
    )
  }, error = function(e) {
    handleResetErrorFn(e)
  })
  })
}
