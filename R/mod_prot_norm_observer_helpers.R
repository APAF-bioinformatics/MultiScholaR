registerProtNormServerObservers <- function(
  input,
  output,
  session,
  selectedTab = NULL,
  workflowData,
  normData,
  experimentPaths,
  omicType,
  experimentLabel,
  generatePreNormalizationQcFn,
  generatePostNormalizationQcFn,
  generateRuvCorrectedQcFn,
  getPlotAestheticsFn,
  getRuvGroupingVariableFn,
  checkMemoryUsageFn = checkProtNormMemoryUsage,
  runTabEntryWorkflowFn = runProtNormTabEntryWorkflow,
  regenerateQcForAestheticChangeFn = regenerateProtNormQcForAestheticChange,
  # KIT-182 (F-e): the tab's run redraws the pre-normalisation figures with the tab's own generator when its source
  # changes; a delegate given here is called with the formals it had before.
  runNormalizationWorkflowFn = function(...) runProtNormNormalizationWorkflow(...,
    generatePreNormalizationQcFn = generatePreNormalizationQcFn),
  runApplyCorrelationObserverFn = runProtNormApplyCorrelationObserver,
  runSkipCorrelationObserverFn = runProtNormSkipCorrelationObserver,
  runResetObserverFn = runProtNormResetObserver,
  runExportObserverFn = runProtNormExportObserver,
  observeFn = shiny::observe,
  observeEventFn = shiny::observeEvent,
  updateRadioButtonsFn = shiny::updateRadioButtons,
  # KIT-304 (R1-04 of AUDIT-KIT-306): shinyjs needs a Shiny session; without one (a call outside a running app) nothing is shown or hidden.
  hideFn = function(id) if (!is.null(shiny::getDefaultReactiveDomain())) shinyjs::hide(id = id),
  showFn = function(id) if (!is.null(shiny::getDefaultReactiveDomain())) shinyjs::show(id = id),
  renderUIFn = shiny::renderUI,
  runRuvCovariatesObserverFn = runProtNormRuvCovariatesObserver
) {
  # KIT-122 (audit F8): the design's choices are the frame's registration (`omicNormDesignChoices`); the observer that
  # called this registrar's own updater ran a no-op on the frame and is gone, with its argument.
  if (!is.null(selectedTab)) {
    observeEventFn(selectedTab(), {
      runTabEntryWorkflowFn(
        selectedTab = selectedTab(),
        workflowData = workflowData,
        normData = normData,
        generatePreNormalizationQcFn = generatePreNormalizationQcFn,
        # KIT-122: on a managed session the worker saves the figures first (NULL with no runner).
        dispatchFiguresFn = protNormFiguresDispatcher(workflowData, getPlotAestheticsFn)
      )
    }, ignoreInit = TRUE)
  }

  observeEventFn(c(input$color_variable, input$shape_variable), {
    regenerateQcForAestheticChangeFn(
      normData = normData,
      generatePreNormalizationQcFn = generatePreNormalizationQcFn,
      generatePostNormalizationQcFn = generatePostNormalizationQcFn,
      generateRuvCorrectedQcFn = generateRuvCorrectedQcFn,
      dispatchFiguresFn = protNormFiguresDispatcher(workflowData, getPlotAestheticsFn)
    )
  })

  observeEventFn(input$run_normalization, {
    if (workflowPressRefused(own = "^normalization-ruv$")) return(invisible(NULL))
    if (refuseMissingReplicateNumber(workflowData$state_manager)) return(invisible(NULL))
    runNormalizationWorkflowFn(
      input = input,
      workflowData = workflowData,
      normData = normData,
      experimentPaths = experimentPaths,
      omicType = omicType,
      experimentLabel = experimentLabel,
      generatePostNormalizationQcFn = generatePostNormalizationQcFn,
      generateRuvCorrectedQcFn = generateRuvCorrectedQcFn,
      getRuvGroupingVariableFn = getRuvGroupingVariableFn
    )
  })

  # KIT-041: on the DIA_LIMPA route the RUV-III factors are covariates computed after the correlation filter (the
  # limpa script's order); the tab's RUV mode offers `covariates` or `skip`, set here once the type is known.
  methodState <- new.env(parent = emptyenv())
  methodState$limpa <- FALSE
  observeFn({
    workflowData$state_update_trigger
    manager <- workflowData$state_manager
    # KIT-304 (K304-05): under the RUV design section the limpa mode comes from the chosen design's row (`legacy` gives
    # covariates, `legacy_correction` gives correction, `none` gives skip), so the inner mode radio is not shown.
    # A workflow type that is not limpa shows the radio again (a new import in the same app session, I-04).
    if (omicGuiRuvDesignEnabled("proteomics")) {
      if (identical(tryCatch(manager$workflow_type, error = function(e) NULL), "DIA_LIMPA")) hideFn(id = "ruv_mode") else showFn(id = "ruv_mode")
    }
    # KIT-345 (P05; DRAFT): on the limpa route the method is the one chosen at protein QC, so the selector is disabled and says which.
    if (!is.null(shiny::getDefaultReactiveDomain())) tryCatch({
      methodState$limpa <- updateProtNormMethodSelector(session, manager, methodState$limpa)
    }, error = function(e) NULL)
    if (identical(tryCatch(manager$workflow_type, error = function(e) NULL), "DIA_LIMPA") &&
        !(shiny::isolate(input$ruv_mode) %||% "") %in% c("covariates", "correction", "skip")) { # KIT-056: correction
      updateRadioButtonsFn(session, "ruv_mode", choices = protNormRuvModeChoices("DIA_LIMPA"), selected = "covariates")
    }
  })

  # G3-10: the texts that differ by route.
  route <- function() {
    workflowData$state_update_trigger
    tryCatch(workflowData$state_manager$workflow_type, error = function(e) NULL)
  }
  output$correlation_help <- shiny::renderUI(shiny::helpText(omicNormCorrelationHelp(route())$filter))
  output$correlation_skip_help <- shiny::renderUI(shiny::helpText(omicNormCorrelationHelp(route())$skip))
  output$norm_method_note <- shiny::renderUI({
    note <- protNormMethodRouteNote(route(), input$norm_method)
    if (!is.null(note)) shiny::helpText(note)
  })

  # KIT-053: the RUV covariates panel exists on the DIA_LIMPA route only (rendered once the type is known).
  output$ruv_covariates_panel <- renderUIFn({
    workflowData$state_update_trigger
    manager <- workflowData$state_manager
    if (!identical(tryCatch(manager$workflow_type, error = function(e) NULL), "DIA_LIMPA")) return(NULL)
    ns <- session$ns
    shiny::tagList(
      shiny::br(),
      shiny::h5("RUV-III Factors as Covariates (DIA with limpa)"),
      shiny::helpText("With the earlier-versions option, a search over control proteins chooses the number of factors and the controls. In covariates mode the factors go into the test and your values are left unchanged; in correction mode they are subtracted from your values before the test."),
      shiny::actionButton(ns("apply_ruv_covariates"), "Compute RUV-III Covariates", class = "btn-primary", width = "100%", icon = shiny::icon("play")),
      shiny::br(), shiny::br(),
      shiny::tagAppendAttributes(shiny::verbatimTextOutput(ns("ruv_covariates_summary")),
        style = "white-space: pre-wrap; word-wrap: break-word;"))
  })

  # KIT-345 (P02): the selected RUV choice is published on the bus for the differential analysis' gate.
  observeFn({
    input$ruv_design; input$ruv_mode; workflowData$ruv_control_list; workflowData$state_update_trigger
    limpa <- identical(tryCatch(workflowData$state_manager$workflow_type, error = function(e) NULL), "DIA_LIMPA")
    # From the chosen design itself, not from whether it is valid: a design that cannot run yet still needs its RUV-III result.
    selected <- limpa && (if (!is.null(input$ruv_design)) !identical(input$ruv_design, "none") else !identical(input$ruv_mode, "skip"))
    if (!identical(shiny::isolate(workflowData$ruv_correction_selected), selected)) workflowData$ruv_correction_selected <- selected
  })

  # KIT-345 (P06): the RUV covariates button waits while a managed proteomics step (the correlation filter) runs.
  runner <- workflowOmicsManagedActions("proteomics")
  if (!is.null(runner) && is.function(runner$step$active)) {
    shown_idle <- TRUE
    observeFn({
      idle <- is.null(runner$step$active())
      if (identical(idle, shown_idle)) return()
      shown_idle <<- idle
      if (!is.null(shiny::getDefaultReactiveDomain())) shinyjs::toggleState("apply_ruv_covariates", condition = idle)
    })
  }

  observeEventFn(input$apply_ruv_covariates, {
    if (refuseMissingReplicateNumber(workflowData$state_manager)) return(invisible(NULL))
    runRuvCovariatesObserverFn(
      input = input,
      output = output,
      workflowData = workflowData,
      normData = normData,
      experimentPaths = experimentPaths,
      omicType = omicType,
      experimentLabel = experimentLabel,
      generateRuvCorrectedQcFn = generateRuvCorrectedQcFn,
      getRuvGroupingVariableFn = getRuvGroupingVariableFn
    )
  })

  observeEventFn(input$apply_correlation_filter, {
    runApplyCorrelationObserverFn(
      input = input,
      output = output,
      workflowData = workflowData,
      normData = normData,
      experimentPaths = experimentPaths,
      omicType = omicType,
      experimentLabel = experimentLabel,
      getRuvGroupingVariableFn = getRuvGroupingVariableFn,
      getPlotAestheticsFn = getPlotAestheticsFn,
      checkMemoryUsageFn = checkMemoryUsageFn,
      generateRuvCorrectedQcFn = generateRuvCorrectedQcFn
    )
  })

  observeEventFn(input$skip_correlation_filter, {
    runSkipCorrelationObserverFn(
      output = output,
      workflowData = workflowData,
      normData = normData,
      experimentPaths = experimentPaths,
      omicType = omicType,
      experimentLabel = experimentLabel,
      getPlotAestheticsFn = getPlotAestheticsFn,
      checkMemoryUsageFn = checkMemoryUsageFn,
      input = input,
      getRuvGroupingVariableFn = getRuvGroupingVariableFn,
      generateRuvCorrectedQcFn = generateRuvCorrectedQcFn
    )
  })

  observeEventFn(input$reset_normalization, {
    runResetObserverFn(
      workflowData = workflowData,
      normData = normData,
      output = output
    )
  })

  observeEventFn(input$export_filtered_session, {
    if (workflowPressRefused()) return(invisible(NULL))
    runExportObserverFn(
      input = input,
      workflowData = workflowData,
      normData = normData,
      experimentPaths = experimentPaths
    )
  })

  invisible(TRUE)
}

#' KIT-120: proteomics' registrations on the shared normalisation frame, named by
#' `omicGuiConfig("proteomics")$norm$server`; mod_omic_norm.R calls it with the frame's state and callbacks. It is the body of the tab's own server shell
#' (`runProtNormModuleServerShell`, removed by KIT-120 W5) on the frame's state: the tab's own fields, the managed actions, the S4 download, the restore, the QC generators, the
#' observers (`registerProtNormServerObservers`) and the outputs (`registerProtNormRenderOutputs`). The frame registers
#' the design's choices and the stage grid's images itself, so neither is registered here; the RUV QC tab's content
#' is the library's single-result entry (`norm$ruv_single_result`, KIT-122): proteomics' plot, summary and table under
#' their own ids, filled here.
#' @param input,output,session The frame's module session.
#' @param context The frame's `workflow_data`, `experiment_paths`, `omic_type`, `experiment_label`, `selected_tab`,
#'   `norm_data`, `add_log`, `plot_aesthetics` and `config` (the last three are not used here).
#'   On a managed session the heavy steps are dispatched to the worker, and (KIT-122, audit F3) so are the QC figures:
#'   the worker saves their products and images (`normalization-qc-figures`) before the generators below and the
#'   publication halves run, which then write the saved images without hydrating the state. With no runner the
#'   generators compute and draw in the application, as before.
#' @return The tab's state, invisibly.
#' @noRd
protNormFrameServer <- function(input, output, session, context) {
  workflowData <- context$workflow_data
  experimentPaths <- context$experiment_paths
  omicType <- context$omic_type
  experimentLabel <- context$experiment_label
  normData <- context$norm_data
  fields <- protNormStateFields()
  for (field in names(fields)) normData[[field]] <- fields[[field]]
  # The tab's own state has no QC plot paths until its first figures (the frame's starts as an empty list).
  normData$qc_plot_paths <- NULL
  if (inherits(session, c("ShinySession", "session_proxy", "MockShinySession"))) {
    installWorkflowOmicsActions(session, workflowData, "proteomics", experimentLabel, experimentPaths)
  }
  # Apply and Skip save at the press, which would make a running step's result outdated.
  registerOmicCommitButtonState("proteomics", c("apply_correlation_filter", "skip_correlation_filter"))
  output$export_s4_compatibility <- protNormS4DownloadHandler(workflowData, normData, experimentPaths, omicType, experimentLabel)
  shiny::observeEvent(workflowData$native_session_restored, {
    restoreProtNormTabState(session, workflowData, normData)
    # The summaries on the page are of the analysis before the load; a reopened project shows the boxes empty.
    normData$correlation_summary_ready <- NULL
    output$correlation_filter_summary <- shiny::renderText("")
    normData$correlation_listed <- NULL
    output$ruv_covariates_summary <- shiny::renderText("")
  }, ignoreInit = TRUE)
  # The Summary's copy makes the session file through this tab's own export when the project has none.
  workflowData$export_session_for_copy <- function() {
    protNormExportSessionForCopy(input, workflowData, normData, experimentPaths)
  }
  output$correlation_removed_samples <- omicsCorrelationRemovedOutput(normData)
  # The filter's summary and list go once the table in use no longer comes through the filter.
  shiny::observe({
    normData$normalisation_runs
    workflowData$state_update_trigger
    workflowData$tab_status
    shiny::isolate(if (isTRUE(normData$correlation_shown) && !omicsCorrelationInUse(workflowData$state_manager)) {
      normData$correlation_shown <- FALSE
      normData$correlation_listed <- NULL
      output$correlation_filter_summary <- shiny::renderText("")
    })
  })
  getPlotAesthetics <- context$plot_aesthetics
  getRuvGroupingVariable <- \() getProtNormRuvGroupingVariable(input$ruv_grouping_variable)
  generators <- protNormQcGenerators(workflowData, normData, experimentPaths, getPlotAesthetics)
  registerProtNormServerObservers(
    input = input, output = output, session = session, selectedTab = context$selected_tab,
    workflowData = workflowData, normData = normData, experimentPaths = experimentPaths,
    omicType = omicType, experimentLabel = experimentLabel,
    generatePreNormalizationQcFn = generators$pre, generatePostNormalizationQcFn = generators$post,
    generateRuvCorrectedQcFn = generators$ruv,
    getPlotAestheticsFn = getPlotAesthetics, getRuvGroupingVariableFn = getRuvGroupingVariable
  )
  # "Apply anyway" and "Cancel" of the question before a whole group is lost.
  shiny::observeEvent(input$confirm_correlation_loss, {
    if (omicsCorrelationGroupConfirmed(normData)) runProtNormApplyCorrelationObserver(input = input, output = output,
      workflowData = workflowData, normData = normData, experimentPaths = experimentPaths, omicType = omicType,
      experimentLabel = experimentLabel, getRuvGroupingVariableFn = getRuvGroupingVariable,
      getPlotAestheticsFn = getPlotAesthetics, generateRuvCorrectedQcFn = generators$ruv)
  })
  shiny::observeEvent(input$cancel_correlation_loss, omicsCorrelationGroupCancelled(normData))
  # KIT-316: the RUV choice diagnostics' requests of the proteomics routes (the frame's own omics register theirs).
  registerProtNormRuvDiagnosticsRequests(input, context$selected_tab, workflowData, normData, context$add_log)
  # KIT-122 (audit F2): the RUV summary reads its run's mode and grouping from the session's owner.
  registerProtNormRenderOutputs(output = output, normData = normData, getManagerFn = \() workflowData$state_manager)
  invisible(normData)
}

#' The S4 compatibility download of proteomics' normalisation tab (`export_s4_compatibility`), for its own shell and
#' for the shared frame (KIT-120).
#' @noRd
protNormS4DownloadHandler <- function(workflowData, normData, experimentPaths, omicType, experimentLabel) {
  shiny::downloadHandler(
    filename = function() paste0(omicType, "_", experimentLabel, "_final_s4.RDS"),
    content = function(file) {
      # A failed download is always explained on the page.
      tryCatch({
        ready <- canProtNormExportFilteredSession(normData$correlation_filtering_complete,
          normData$correlation_filtered_obj)
        if (!ready) rlang::abort(protNormCorrelationStepText(), class = "prot_norm_export_too_early")
        # KIT-206: refused when the current table is not the tab's last result.
        assertProtNormExportHeadCurrent(workflowData$state_manager, normData$correlation_filtered_obj)
        names <- resolveProtNormCorrelationTableNames(workflowData$state_manager, normData$ruv_optimization_result,
          workflowData$ruv_optimization_result)
        # A new normalisation run removes the filter's table and leaves the tab's flag set.
        if (!file.exists(file.path(experimentPaths$protein_qc_dir, names$tsvFilename))) {
          rlang::abort(protNormCorrelationStepText(), class = "prot_norm_export_too_early")
        }
        canonical <- file.path(experimentPaths$protein_qc_dir, names$rdsFilename)
        exportDIAS4Compatibility(workflowData$state_manager, canonical)
        if (!file.copy(canonical, file, overwrite = TRUE)) rlang::abort("the RDS file could not be copied to the download")
        # KIT-061 (D2): no copy to the integration folder, which holds only the integration input.
      }, error = function(e) {
        message <- paste("Error exporting session:", cli::ansi_strip(conditionMessage(e)))
        logger::log_error(logger::skip_formatter(message))
        shiny::showNotification(message, type = "error", duration = 10)
        stop(e)
      })
    }
  )
}

#' A restored native session's normalisation tab state (the `native_session_restored` observer's body), for the tab's
#' own shell and for the shared frame (KIT-120).
#' @noRd
restoreProtNormTabState <- function(session, workflowData, normData) {
  manager <- workflowData$state_manager
  withDIAStateScope(manager, function() {
    context <- manager$.context
    extra <- context$native_extra_references %||% list()
    metadata <- if (!is.null(context$native_metadata_reference))
      resolveDIAStateValue(context, context$native_metadata_reference) else list()
    normData$normalization_input_reference <- extra$normalization_input_reference %||%
      getDIAStateReference(manager, "protein_replicate_filtered")
    normData$normalized_protein_obj <- extra$normalized_protein_obj %||% getDIAStateReference(manager, "normalized")
    normData$ruv_normalized_obj <- extra$ruv_normalized_obj %||%
      getDIAStateReference(manager, "ruv_corrected") %||% getDIAStateReference(manager, "normalized")
    normData$correlation_filtered_obj <- getDIAStateReference(manager, "correlation_filtered")
    # GUI audit P-35 (review): a restored session's RUV covariates start from its own correlation result.
    normData$ruv_covariates_input_reference <- NULL
    if (protNormRuvFailed(workflowData)) workflowData$ruv_run_failed <- FALSE
    active_history <- diaStateHistory(manager)
    normalized_active <- any(c("normalized", "ruv_corrected", "correlation_filtered") %in% active_history)
    normData$normalization_complete <- normalized_active && !is.null(normData$normalized_protein_obj)
    normData$ruv_complete <- normalized_active && !is.null(normData$ruv_normalized_obj)
    normData$correlation_filtering_complete <- "correlation_filtered" %in% active_history &&
      !is.null(normData$correlation_filtered_obj)
    if (!normalized_active) normData$normalized_protein_obj <- normData$ruv_normalized_obj <- NULL
    # the third heading says what the reopened analysis's RUV step did, from its record
    omicNormSetRuvDesignResult(normData, NULL, "proteomics")
    normData$ruv_covariates_complete <- FALSE
    normData$ruv_record_result <- omicNormRuvRecordedResult(manager)
    if (!"correlation_filtered" %in% active_history) normData$correlation_filtered_obj <- normData$correlation_listed <- NULL
    ruv <- metadata$ruv_optimization_result
    if (!is.null(ruv$best_cancor_plot) && !inherits(ruv$best_cancor_plot, "grob"))
      ruv$best_cancor_plot <- ggplot2::ggplotGrob(stripProtNormQcPlotOwners(ruv$best_cancor_plot))
    normData$ruv_optimization_result <- ruv
    normData$best_k <- metadata$ruv_k
    normData$control_genes_index <- ruv$best_control_genes_index
    normData$correlation_threshold <- metadata$correlation_threshold
    normData$pre_norm_qc_generated <- FALSE
    # VAL-1254: the RUV options of the run go back on the tab, so that a second run is the same run. A session saved
    # before they were kept leaves the tab as it is.
    normData$ruv_run_inputs <- metadata$ruv_run_inputs
    restore <- metadata$ruv_run_inputs
    restore$min_pearson_correlation_threshold <- metadata$correlation_threshold %||% restore$min_pearson_correlation_threshold
    # A skipped filter is saved with a threshold of 0, as an applied threshold of 0 is; only the filter's state says which.
    if (!is.null(restore$min_pearson_correlation_threshold) && "correlation_filtered" %in% active_history &&
        isTRUE(readDIAStateMetadata(manager, getDIAStateReference(manager, "correlation_filtered"))$config$skipped)) {
      restore$min_pearson_correlation_threshold <- omicNormCorrelationThresholdDefault()
    }
    if (isTRUE(metadata$normalization_method %in% omicGuiProteomicsNorm()$panels$between_sample$methods))
      restore$norm_method <- metadata$normalization_method
    if (length(restore)) normData$ruv_restore <- list(values = restore, at = Sys.time())
    normData$plot_refresh_trigger <- normData$plot_refresh_trigger + 1L
    # KIT-216 (I04): the selector is preset only with one of its own choices (a DIA-with-limpa archive states the
    # protein QC step's method, which the classic selector may not offer).
    if (isTRUE(metadata$normalization_method %in% omicGuiProteomicsNorm()$panels$between_sample$methods))
      shiny::updateSelectInput(session, "norm_method", selected = metadata$normalization_method)
    noticeProtNormScaleNoLongerOffered(metadata$normalization_method, normalised = normalized_active || "protein_normalised" %in% active_history)
    invisible(NULL)
  })
}

#' One line when a reopened classic proteomics project's record used the withdrawn `scale` method (VAL-1203; the
#' VAL-946 precedent: the record and replay are unchanged, the screen says the choice is no longer offered).
#' @param method The recorded between-sample method.
#' @param showFn The notification function (injected for tests).
#' @param normalised Whether the saved project had been normalised (a selector left on `scale` and never run needs no notice).
#' @return `TRUE` when the notice was shown, invisibly.
#' @noRd
noticeProtNormScaleNoLongerOffered <- function(method, showFn = shiny::showNotification, normalised = TRUE) {
  if (!identical(method, "scale") || !isTRUE(normalised)) return(invisible(FALSE))
  if (identical(showFn, shiny::showNotification) && is.null(shiny::getDefaultReactiveDomain())) return(invisible(FALSE))
  # DRAFT WORDING (VAL-1203)
  showFn("This project was normalised with 'Scale (Median Absolute Values)', which this version no longer offers for new runs; the saved results are unchanged.",
    type = "warning", duration = 15)
  invisible(TRUE)
}

#' The tab's three QC generators on its state (pre-normalisation, post-normalisation, RUV-corrected), as the tab's own
#' shell builds them; for the shared frame (KIT-120).
#' @noRd
protNormQcGenerators <- function(workflowData, normData, experimentPaths, getPlotAesthetics) {
  list(
    pre = function() {
      normData$qc_plot_paths <- generateProtNormPreNormalizationQcArtifacts(
        stateManager = workflowData$state_manager,
        qcDir = experimentPaths$protein_qc_dir,
        aesthetics = getPlotAesthetics(),
        qcPlotPaths = normData$qc_plot_paths
      )
    },
    post = function(normalizedS4) {
      normData$qc_plot_paths <- generateProtNormPostNormalizationQcArtifacts(
        normalizedS4 = normalizedS4,
        qcDir = normData$publication_paths$protein_qc_dir %||% experimentPaths$protein_qc_dir,
        aesthetics = getPlotAesthetics(),
        qcPlotPaths = normData$qc_plot_paths
      )
      normData$plot_refresh_trigger <- normData$plot_refresh_trigger + 1
    },
    ruv = function(ruvCorrectedS4) {
      normData$qc_plot_paths <- generateProtNormRuvCorrectedQcArtifacts(
        ruvCorrectedS4 = ruvCorrectedS4,
        qcDir = normData$publication_paths$protein_qc_dir %||% experimentPaths$protein_qc_dir,
        aesthetics = getPlotAesthetics(),
        qcPlotPaths = normData$qc_plot_paths
      )
      normData$plot_refresh_trigger <- normData$plot_refresh_trigger + 1
    }
  )
}

#' The between-sample method selector on the DIA with limpa route (KIT-345 P05; V-15): disabled and showing the method chosen at
#' protein QC (by its code, so the box and its label agree); back to the tab's default, enabled, when the route is not limpa any more.
#' @param previousLimpa Whether the previous call was on the limpa route.
#' @return Whether this call is on the limpa route.
#' @noRd
updateProtNormMethodSelector <- function(session, manager, previousLimpa = FALSE) {
  limpa <- identical(tryCatch(manager$workflow_type, error = function(e) NULL), "DIA_LIMPA")
  code <- if (limpa) tryCatch(diaLimpaNormMethod(manager), error = function(e) "none") else NULL
  selected <- if (limpa && code %in% c("cyclicloess", "quantile", "none")) code else if (previousLimpa && !limpa) "cyclicloess"
  shiny::updateSelectInput(session, "norm_method", selected = selected, label = if (limpa)
    sprintf("On this route the between-sample normalisation is the one chosen at protein QC: %s.", diaLimpaNormMethodName(code)) else "Normalisation Method:")
  if (limpa) shinyjs::disable("norm_method") else shinyjs::enable("norm_method")
  limpa
}
