# MultiScholaR: Interactive Multi-Omics Analysis
# Copyright (C) 2024-2026 Ignatius Pang, William Klare, and APAF-bioinformatics
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.

#' @title Peptide Intensity Filter Module
#'
#' @description A Shiny module for applying peptide intensity filtering.
#'
#' @name mod_prot_qc_peptide_intensity
#' @param id,workflowData,minRepsPerGroup,minGroups,updateMissingValueParametersFn Runtime inputs used by this function; see the usage section for accepted values.
NULL

#' @rdname mod_prot_qc_peptide_intensity
#' @export
#' @importFrom shiny NS tagList tabPanel br fluidRow column wellPanel h4 p hr numericInput helpText div actionButton verbatimTextOutput plotOutput
mod_prot_qc_peptide_intensity_ui <- function(id) {
  ns <- shiny::NS(id)
  
  shiny::tabPanel(
    "Intensity Filter",
    shiny::br(),
    shiny::fluidRow(
      shiny::column(4,
        shiny::wellPanel(
          shiny::h4("Missing Value Parameters & Intensity Filter"),
          shiny::p("Configure missing value thresholds and filter peptides on intensity and missing values."),
          shiny::hr(),
          
          # Strict Mode Toggle
          shiny::checkboxInput(ns("use_strict_mode"), 
            "Strict Mode (No Missing Values Allowed)", 
            value = FALSE,
            width = "100%"
          ),
          shiny::helpText("When enabled, keeps only peptides measured at or above the intensity threshold set below in every run. Overrides the flexible threshold settings below."),
          
          shiny::hr(),
          
          # Flexible mode parameters
          shiny::conditionalPanel(
            condition = paste0("!input['", ns("use_strict_mode"), "']"),
            
            shiny::h5("Missing Value Parameters (Flexible Mode)"),
            shiny::numericInput(ns("min_reps_per_group"), 
              "Min Replicates per Group", 
              value = 2, min = 1, max = 10, step = 1,
              width = "100%"
            ),
            shiny::helpText("Minimum valid measurements required within each group (default: 2)"),
            
            shiny::numericInput(ns("min_groups"), 
              "Min Groups Required", 
              value = 2, min = 1, max = 10, step = 1,
              width = "100%"
            ),
            shiny::helpText("Minimum groups that must meet the replicate threshold (default: 2)"),
            shiny::helpText(PROTEIN_DIA_ONE_GROUP_SENTENCE),
            
            shiny::hr(),
            
            # Executed direct-count rules (read-only display)
            shiny::h5("Executed Count Rules"),
            shiny::p(class = "qc-info-box",
              shiny::strong("The filter applies these counts directly to distinct design runs:"),
              shiny::br(),
              shiny::textOutput(ns("calculated_groupwise_percent"), inline = TRUE),
              shiny::br(),
              shiny::textOutput(ns("calculated_max_groups_percent"), inline = TRUE)
            ),
            
            shiny::hr()
          ),
          
          # Intensity cutoff
          shiny::h5("Intensity Threshold"),
          shiny::numericInput(ns("intensity_cutoff_percentile"), 
            "Peptide Intensity Cutoff Percentile (%)", 
            value = 1, min = 0.1, max = 10, step = 0.1,
            width = "100%"
          ),
          shiny::helpText("Intensity threshold percentile (default: 1%)"),
          
          shiny::hr(),
          shiny::div(
            shiny::actionButton(ns("apply_intensity_filter"), "Apply Filter", 
              class = "btn-primary", width = "48%"),
            shiny::actionButton(ns("revert_intensity"), "Undo last step", 
              class = "btn-warning", width = "48%", style = "margin-left: 4%")
          )
        )
      ),
      shiny::column(8,
        shiny::verbatimTextOutput(ns("intensity_results")),
        shiny::br(),
        shinyjqui::jqui_resizable(
          shiny::plotOutput(ns("intensity_plot"), height = "800px", width = "100%")
        )
      )
    )
  )
}

#' @rdname mod_prot_qc_peptide_intensity
#' @export
#' @importFrom shiny moduleServer reactiveVal observeEvent req showNotification removeNotification renderText renderPlot
#' @importFrom logger log_info log_error
#' @importFrom grid grid.draw
buildPeptideIntensityThresholdPreview <- function(workflowData,
                                                 minRepsPerGroup,
                                                 minGroups,
                                                 updateMissingValueParametersFn = updateMissingValueParameters) {
  shiny::req(workflowData$state_manager)
  validate_preview_count <- function(value, name) {
    # KIT-329: an input the browser has not sent yet (NULL; the design step has just shown this tab) is waited for, not
    # an error. A cleared or invalid entry still gets the message below.
    if (is.null(value)) shiny::req(FALSE)
    numeric_value <- suppressWarnings(as.numeric(value))
    if (length(numeric_value) != 1L || is.na(numeric_value) ||
        !is.finite(numeric_value) || numeric_value < 1L ||
        numeric_value != floor(numeric_value)) {
      stop(sprintf("%s must be a positive integer.", name), call. = FALSE)
    }
    as.integer(numeric_value)
  }
  minRepsPerGroup <- validate_preview_count(minRepsPerGroup, "Min replicates per group")
  minGroups <- validate_preview_count(minGroups, "Min groups")

  list(
    groupwiseText = sprintf(
      "Group passes: >= %d distinct observed runs",
      minRepsPerGroup
    ),
    maxGroupsText = sprintf(
      "Peptide passes: >= %d biological groups",
      minGroups
    )
  )
}

.peptideIntensitySummaryFromObject <- function(object) {
  if (!base::isS4(object) || !"args" %in% methods::slotNames(object)) {
    return(NULL)
  }
  object@args$peptideIntensityFiltering$filter_summary
}

runPeptideIntensityRevertStep <- function(workflowData) {
  history <- diaStateHistory(workflowData$state_manager)
  if (length(history) <= 1) {
    stop("There is no earlier step to go back to.")
  }

  previousState <- history[length(history) - 1]
  revertedS4 <- selectDIAStateReference(workflowData$state_manager, previousState)
  logger::log_info(paste("Reverted intensity filtering to", previousState))

  list(
    previousState = previousState,
    revertedS4 = revertedS4,
    resultText = qcUndoDoneText(previousState)
  )
}

runPeptideIntensityRevertObserver <- function(workflowData,
                                              output,
                                              runRevertStepFn = runPeptideIntensityRevertStep,
                                              renderTextFn = shiny::renderText,
                                              showNotificationFn = shiny::showNotification,
                                              logErrorFn = logger::log_error) {
  withDIAStateScope(getDIAActiveManager(), function() {
  tryCatch({
    revertResult <- runRevertStepFn(workflowData = workflowData)
    output$intensity_results <- renderPeptideQcResultText(revertResult$resultText, renderTextFn)
    showNotificationFn("Undone.", type = "message")

    list(
      status = "success",
      revertResult = revertResult
    )
  }, error = function(e) {
    errorMessage <- paste("The step could not be undone:", e$message)
    logErrorFn(errorMessage)
    showNotificationFn(errorMessage, type = "error")

    list(
      status = "error",
      errorMessage = errorMessage
    )
  })
  })
}

runPeptideIntensityApplyStep <- function(workflowData,
                                         useStrictMode,
                                         minRepsPerGroup,
                                         minGroups,
                                         intensityCutoffPercentile,
                                         updateConfigParameterFn = updateConfigParameter,
                                         updateMissingValueParametersFn = updateMissingValueParameters,
                                         peptideIntensityFilteringFn = peptideIntensityFiltering,
                                         logInfoFn = logger::log_info,
                                         nowFn = Sys.time) {
  runDIAReferencePeptideGroups(workflowData, "peptideIntensityFiltering",
    qcWithBusControls(list(strict_mode = useStrictMode, min_reps_per_group = minRepsPerGroup, min_groups = minGroups, peptides_intensity_cutoff_percentile = intensityCutoffPercentile, grouping_variable = "group"), workflowData), "intensity_filtered", "Applied peptide intensity filter")
}

updatePeptideIntensityOutputs <- function(output,
                                          intensityPlot,
                                          intensityResult,
                                          omicType,
                                          experimentLabel,
                                          renderTextFn = shiny::renderText,
                                          updateProteinFilteringFn = updateProteinFiltering, projectDirs = NULL) {
  output$intensity_results <- renderPeptideQcResultText(intensityResult$resultText, renderTextFn)

  plot_arguments <- list(
    data = intensityResult$filteringSummary %||% intensityResult$filteredS4@peptide_data,
    step_name = "5_intensity_filtered",
    omic_type = omicType,
    experiment_label = experimentLabel,
    return_grid = TRUE,
    overwrite = TRUE
  )
  if (!is.null(projectDirs)) plot_arguments$project_dirs <- projectDirs
  plotGrid <- if (!is.null(intensityResult$stateReference)) {
    publishDIAQvalueOutput(getDIAActiveManager(), intensityResult, plot_arguments, updateProteinFilteringFn)
  } else do.call(updateProteinFilteringFn, plot_arguments)
  intensityPlot(plotGrid)

  invisible(plotGrid)
}

runPeptideIntensityApplyObserver <- function(workflowData,
                                             useStrictMode,
                                             minRepsPerGroup,
                                             minGroups,
                                             intensityCutoffPercentile,
                                             output,
                                             intensityPlot,
                                             omicType,
                                             experimentLabel,
                                             runApplyStepFn = runPeptideIntensityApplyStep,
                                             updateOutputsFn = updatePeptideIntensityOutputs,
                                             showNotificationFn = shiny::showNotification,
                                             removeNotificationFn = shiny::removeNotification,
                                             logErrorFn = logger::log_error, experimentPaths = NULL) {
  withDIAStateScope(getDIAActiveManager(), function() {
  showNotificationFn(
    "Applying intensity filter...",
    id = "intensity_working",
    duration = NULL
  )

  tryCatch({
    intensityResult <- runApplyStepFn(
      workflowData = workflowData,
      useStrictMode = useStrictMode,
      minRepsPerGroup = minRepsPerGroup,
      minGroups = minGroups,
      intensityCutoffPercentile = intensityCutoffPercentile
    )

    output_arguments <- list(
      output = output,
      intensityPlot = intensityPlot,
      intensityResult = intensityResult,
      omicType = omicType,
      experimentLabel = experimentLabel
    )
    if (!is.null(experimentPaths)) {
      output_arguments$projectDirs <- stats::setNames(
        list(experimentPaths), paste(omicType, experimentLabel, sep = "_")
      )
    }
    plotGrid <- do.call(updateOutputsFn, output_arguments)

    removeNotificationFn("intensity_working")
    showNotificationFn("Intensity filter applied successfully", type = "message")

    list(
      status = "success",
      intensityResult = intensityResult,
      plotGrid = plotGrid
    )
  }, error = function(e) {
    errorMessage <- paste("Error applying intensity filter:", e$message)
    logErrorFn(errorMessage)
    showQcApplyFailure(e, errorMessage, showNotificationFn) # G3-20
    removeNotificationFn("intensity_working")

    list(
      status = "error",
      errorMessage = errorMessage
    )
  })
  })
}

setupPeptideIntensityServerBootstrap <- function(input,
                                                 output,
                                                 workflowData,
                                                 intensityPlot,
                                                 omicType,
                                                 experimentLabel,
                                                 buildThresholdPreviewFn = buildPeptideIntensityThresholdPreview,
                                                 runApplyObserverFn = runPeptideIntensityApplyObserver,
                                                 runRevertObserverFn = runPeptideIntensityRevertObserver,
                                                 reactiveFn = shiny::reactive,
                                                 renderTextFn = shiny::renderText,
                                                 observeEventFn = shiny::observeEvent,
                                                 renderPlotFn = shiny::renderPlot,
                                                 reqFn = shiny::req,
                                                 gridDrawFn = grid::grid.draw, experimentPaths = NULL,
                                                 plotIdentityFn = NULL) {
  thresholdPreview <- reactiveFn({
    buildThresholdPreviewFn(
      workflowData = workflowData,
      minRepsPerGroup = input$min_reps_per_group,
      minGroups = input$min_groups
    )
  })

  output$calculated_groupwise_percent <- renderTextFn({
    thresholdPreview()$groupwiseText
  })

  output$calculated_max_groups_percent <- renderTextFn({
    thresholdPreview()$maxGroupsText
  })

  observeEventFn(input$apply_intensity_filter, {
    apply_arguments <- list(
      workflowData = workflowData,
      useStrictMode = isTRUE(input$use_strict_mode),
      minRepsPerGroup = input$min_reps_per_group,
      minGroups = input$min_groups,
      intensityCutoffPercentile = input$intensity_cutoff_percentile,
      output = output,
      intensityPlot = intensityPlot,
      omicType = omicType,
      experimentLabel = experimentLabel
    )
    if (!is.null(experimentPaths)) apply_arguments$experimentPaths <- experimentPaths
    do.call(runApplyObserverFn, apply_arguments)
  })

  installQcUndoGuard(input, "revert_intensity", workflowData, observeEventFn = observeEventFn, undo = function() {
    runRevertObserverFn(
      workflowData = workflowData,
      output = output
    )
  })

  output$intensity_plot <- if (is.null(plotIdentityFn)) renderPlotFn({
    reqFn(intensityPlot())
    gridDrawFn(intensityPlot())
  }) else renderPlotFn({
    reqFn(intensityPlot())
    gridDrawFn(intensityPlot())
  }, alt = function() plotIdentityFn())

  list(
    thresholdPreview = thresholdPreview,
    reason = "wired"
  )
}

mod_prot_qc_peptide_intensity_server <- function(id, workflow_data, omic_type, experiment_label, experiment_paths = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    intensity_plot <- shiny::reactiveVal(NULL)
    intensity_plot_identity <- shiny::reactiveVal("Peptide intensity filtering summary")
    dropOmicQcOnRestart(workflow_data, output, "peptide_qc-intensity_filter", list(intensity_plot), "intensity_results") # G3-01, G1-07

    # KIT-014: the managed worker when the session carries a managed application (KIT-008 pattern), else the
    # same registered declaration in process.
    managed_step <- installWorkflowManagedStep(session, input, workflow_data, "peptide_intensity_filter",
      publication = list(experiment_label = experiment_label, experiment_paths = experiment_paths, omic_type = omic_type),
      ui = list(text = "intensity_results", plot = "intensity_plot", ack = "workflow_ack", notification = "intensity_working",
        label = "peptide intensity filter", step_label = "5_intensity_filtered", plot_identity = intensity_plot_identity),
      deliver = function(result) {
        arguments <- list(output = output, intensityPlot = intensity_plot, intensityResult = result,
          omicType = omic_type, experimentLabel = experiment_label)
        if (!is.null(experiment_paths)) arguments$projectDirs <- stats::setNames(list(experiment_paths),
          paste(omic_type, experiment_label, sep = "_"))
        do.call(updatePeptideIntensityOutputs, arguments)
      })

    # G1-32 (S-8): on DIA, asked before going on without the Q-value limit.
    ask_qvalue <- installQcQvalueQuestion(input, session, workflow_data, "intensity_without_qvalue", "^peptide_intensity_filter$")

    apply_arguments <- list(
      input = input,
      output = output,
      workflowData = workflow_data,
      intensityPlot = intensity_plot,
      omicType = omic_type,
      experimentLabel = experiment_label,
      runApplyObserverFn = function(...) {
        arguments <- list(...)
        ask_qvalue(function() {
          if (!is.null(workflowSessionApplication(session))) {
            if (!protQcManagedApplyAllowed(workflow_data, "peptide intensity filter", "intensity_filtered", managed_step, head = FALSE)) return(invisible(NULL)) # KIT-279
            managed_step$apply(qcWithBusControls(list(strict_mode = isTRUE(input$use_strict_mode), min_reps_per_group = input$min_reps_per_group,
              min_groups = input$min_groups, peptides_intensity_cutoff_percentile = input$intensity_cutoff_percentile,
              grouping_variable = "group"), workflow_data)) # KIT-312: the design tab's supplied controls
            return(invisible(NULL))
          }
          do.call(runPeptideIntensityApplyObserver, arguments)
        })
      },
      runRevertObserverFn = function(...) {
        managed_step$cancel("reverted")
        runPeptideIntensityRevertObserver(...)
      },
      plotIdentityFn = intensity_plot_identity
    )
    if (!is.null(experiment_paths)) apply_arguments$experimentPaths <- experiment_paths
    do.call(setupPeptideIntensityServerBootstrap, apply_arguments)
  })
}
