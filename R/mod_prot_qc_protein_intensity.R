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

#' @title Protein Intensity Filter Module
#'
#' @description A Shiny module for applying protein intensity and missing value filters.
#'
#' @name mod_prot_qc_protein_intensity
#' @param id,workflowData,useStrictMode,minRepsPerGroup,minGroups,intensityCutoffPercentile,updateConfigParameterFn,updateMissingValueParametersFn,removeRowsWithMissingValuesPercentFn,logInfoFn,nowFn Runtime inputs used by this function; see the usage section for accepted values.
NULL

#' @rdname mod_prot_qc_protein_intensity
#' @export
#' @importFrom shiny NS tagList tabPanel br fluidRow column wellPanel h4 p hr checkboxInput helpText conditionalPanel h5 numericInput div actionButton verbatimTextOutput plotOutput strong
mod_prot_qc_protein_intensity_ui <- function(id) {
  ns <- shiny::NS(id)
  
  shiny::tabPanel(
    "Protein Intensity Filter",
    shiny::br(),
    shiny::fluidRow(
      shiny::column(4,
        shiny::wellPanel(
          shiny::h4("Missing Value Parameters & Intensity Filter"),
          shiny::p("Configure missing value thresholds and filter proteins on intensity and missing values."),
          shiny::hr(),
          
          # Strict Mode Toggle
          shiny::checkboxInput(ns("use_strict_mode"), 
            "Strict Mode (No Missing Values Allowed)", 
            value = FALSE,
            width = "100%"
          ),
          shiny::helpText("When enabled, removes any protein with missing values in ANY sample across all groups. Overrides flexible threshold settings below."),
          
          shiny::hr(),
          
          # Flexible mode parameters (shown when strict mode is OFF)
          shiny::conditionalPanel(
            condition = paste0("!input['", ns("use_strict_mode"), "']"),
            
            # Missing value parameters (chunk 20)
            shiny::h5("Missing Value Parameters (Flexible Mode)"),
            shiny::numericInput(ns("min_reps_per_group"), 
              "Min Replicates per Group", 
              value = 2, min = 1, max = 10, step = 1,
              width = "100%"
            ),
            shiny::helpText("At least this many values in the largest group (default: 2). Smaller groups are held to the same share of missing values, so they may keep proteins with fewer values. A group smaller than this number needs every value."),
            
            shiny::numericInput(ns("min_groups"), 
              "Min Groups Required", 
              value = 2, min = 1, max = 10, step = 1,
              width = "100%"
            ),
            shiny::helpText("Minimum groups that must meet the replicate threshold (default: 2)"),
            shiny::helpText("The last QC step, Protein Replicate Filter, uses this number too: it keeps a protein only if it has at least 2 values in each of this many groups."),
            shiny::helpText("Samples marked as pooled or QC on the Design page are not counted here and are not in the differential analysis. Blank and empty samples are removed when the design is saved. Reference samples count as ordinary samples."),
            # KIT-280 (VAL-354, VAL-365): drafts for the owner's wording pass.
            shiny::helpText("A value at or below the percentile below counts as present: only an absent value counts as missing."),
            shiny::helpText(PROTEIN_DIA_PEPTIDE_FILTER_SENTENCE),
            shiny::helpText(PROTEIN_DIA_ONE_GROUP_SENTENCE),
            
            shiny::hr(),
            
            # Calculated percentages (read-only display)
            shiny::h5("Calculated Thresholds"),
            shiny::p(class = "qc-info-box",
              shiny::strong("These values are automatically calculated from your replicate settings above:"),
              shiny::br(),
              shiny::textOutput(ns("calculated_groupwise_percent"), inline = TRUE),
              shiny::br(),
              shiny::textOutput(ns("calculated_max_groups_percent"), inline = TRUE)
            ),
            
            shiny::hr()
          ),
          
          # Intensity cutoff (always shown)
          shiny::h5("Intensity Threshold"),
          shiny::numericInput(ns("proteins_intensity_cutoff_percentile"), 
            "Low-intensity marking percentile (%)", 
            value = 1, min = 0.1, max = 10, step = 0.1,
            width = "100%"
          ),
          shiny::helpText(paste("Values at or below this percentile of all values are marked in the results table;",
            "marking does not remove proteins. Treat a significant result that rests on a marked value with caution.")),
          
          shiny::hr(),
          shiny::div(
            shiny::actionButton(ns("apply_protein_intensity_filter"), "Apply Filter", 
              class = "btn-primary", width = "48%"),
            shiny::actionButton(ns("revert_protein_intensity_filter"), "Undo last step", 
              class = "btn-warning", width = "48%", style = "margin-left: 4%")
          )
        )
      ),
      shiny::column(8,
        shiny::verbatimTextOutput(ns("protein_intensity_filter_results")),
        shiny::br(),
        shinyjqui::jqui_resizable(
          shiny::plotOutput(ns("protein_intensity_filter_plot"), height = "800px", width = "100%")
        )
      )
    )
  )
}

#' @rdname mod_prot_qc_protein_intensity
#' @export
#' @importFrom shiny moduleServer reactiveVal observeEvent req showNotification removeNotification renderText renderPlot
#' @importFrom logger log_info log_error
#' @importFrom grid grid.draw
runProteinIntensityFilterApplyStep <- function(workflowData,
                                               useStrictMode,
                                               minRepsPerGroup,
                                               minGroups,
                                               intensityCutoffPercentile,
                                               updateConfigParameterFn = updateConfigParameter,
                                               updateMissingValueParametersFn = updateMissingValueParameters,
                                               removeRowsWithMissingValuesPercentFn = removeRowsWithMissingValuesPercent,
                                               logInfoFn = logger::log_info,
                                               nowFn = Sys.time) {
  assertProtQcHeadNotNormalised(workflowData) # KIT-182 (VAL-91 D1)
  pending <- if (identical(workflowData$state_manager$current_state, "protein_intensity_filtered"))
    resumeDIAProteinAction(workflowData, "protein_intensity_filtered") else NULL
  if (!is.null(pending)) return(pending)
  assertQcStepNotApplied(workflowData, "protein_intensity_filtered") # KIT-279 (VAL-359 (1))
  # KIT-015: an unmanaged launch runs the registered declaration in process with its production variant.
  entry <- workflowActionSpec("protein_intensity_filter")
  parameters <- qcWithBusControls(list(strict_mode = isTRUE(useStrictMode), min_reps_per_group = minRepsPerGroup, min_groups = minGroups,
    proteins_intensity_cutoff_percentile = intensityCutoffPercentile), workflowData) # KIT-312: the design tab's supplied controls
  validateWorkflowActionParameters(entry$name, parameters, workflowExecutionPolicy(FALSE), resolved = FALSE)
  value <- computeDIAReferenceProteinIntensityFilter(workflowData$state_manager, getDIAStateReference(workflowData$state_manager),
    parameters, variant = entry$default_variant, now_fn = nowFn)
  return(finishDIAReferenceProteinStep(workflowData, value))
}

updateProteinIntensityFilterOutputs <- function(output,
                                                proteinIntensityFilterPlot,
                                                intensityFilterResult,
                                                omicType,
                                                experimentLabel,
                                                renderTextFn = shiny::renderText,
                                                updateProteinFilteringFn = updateProteinFiltering) {
  output$protein_intensity_filter_results <- renderPeptideQcResultText(intensityFilterResult$resultText, renderTextFn)

  plotGrid <- publishDIAProteinProgress(intensityFilterResult, "11_protein_intensity_filtered", omicType,
    experimentLabel, updateProteinFilteringFn, intensityFilterResult$filteredS4)
  proteinIntensityFilterPlot(plotGrid)

  invisible(plotGrid)
}

runProteinIntensityFilterApplyObserver <- function(workflowData,
                                                   useStrictMode,
                                                   minRepsPerGroup,
                                                   minGroups,
                                                   intensityCutoffPercentile,
                                                   output,
                                                   proteinIntensityFilterPlot,
                                                   omicType,
                                                   experimentLabel,
                                                   runApplyStepFn = runProteinIntensityFilterApplyStep,
                                                   updateOutputsFn = updateProteinIntensityFilterOutputs,
                                                   showNotificationFn = shiny::showNotification,
                                                   removeNotificationFn = shiny::removeNotification,
                                                   logInfoFn = logger::log_info,
                                                   logErrorFn = logger::log_error) {
  withDIAStateScope(getDIAActiveManager(), function() {
  showNotificationFn(
    "Applying protein intensity filter...",
    id = "protein_intensity_filter_working",
    duration = NULL
  )

  tryCatch({
    intensityFilterResult <- runApplyStepFn(
      workflowData = workflowData,
      useStrictMode = useStrictMode,
      minRepsPerGroup = minRepsPerGroup,
      minGroups = minGroups,
      intensityCutoffPercentile = intensityCutoffPercentile
    )

    plotGrid <- updateOutputsFn(
      output = output,
      proteinIntensityFilterPlot = proteinIntensityFilterPlot,
      intensityFilterResult = intensityFilterResult,
      omicType = omicType,
      experimentLabel = experimentLabel
    )

    logInfoFn("Protein intensity filter applied successfully")
    removeNotificationFn("protein_intensity_filter_working")
    showNotificationFn("Protein intensity filter applied successfully", type = "message")

    list(
      status = "success",
      intensityFilterResult = intensityFilterResult,
      plotGrid = plotGrid
    )
  }, error = function(e) {
    errorMessage <- paste("Error applying protein intensity filter:", e$message)
    logErrorFn(errorMessage)
    showQcApplyFailure(e, errorMessage, showNotificationFn) # G3-20
    removeNotificationFn("protein_intensity_filter_working")

    list(
      status = "error",
      errorMessage = errorMessage
    )
  })
  })
}

runProteinIntensityFilterRevertStep <- function(workflowData) {
  shiny::req(workflowData$state_manager)
  history <- diaStateHistory(workflowData$state_manager)

  if (length(history) <= 1) {
    stop("There is no earlier step to go back to.")
  }

  previousState <- history[length(history) - 1]
  revertedS4 <- selectDIAStateReference(workflowData$state_manager, previousState)

  list(
    previousState = previousState,
    revertedS4 = revertedS4,
    resultText = qcUndoDoneText(previousState)
  )
}

runProteinIntensityFilterRevertObserver <- function(workflowData,
                                                    output,
                                                    runRevertStepFn = runProteinIntensityFilterRevertStep,
                                                    renderTextFn = shiny::renderText,
                                                    showNotificationFn = shiny::showNotification,
                                                    logInfoFn = logger::log_info,
                                                    logErrorFn = logger::log_error) {
  withDIAStateScope(getDIAActiveManager(), function() {
  tryCatch({
    revertResult <- runRevertStepFn(workflowData = workflowData)
    output$protein_intensity_filter_results <- renderPeptideQcResultText(revertResult$resultText, renderTextFn)
    logInfoFn(paste("Reverted protein intensity filter to", revertResult$previousState))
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

# The design matrix of the current state, for the "Calculated Thresholds" box. NULL when there is no state yet.
readProteinIntensityDesignMatrix <- function(workflowData) {
  manager <- workflowData$state_manager
  if (is.null(manager)) return(NULL)
  withDIAStateScope(manager, function() {
    readDIAExecutionComponents(manager, getDIAStateReference(manager), fields = "design_matrix")@design_matrix
  })
}

# The two read-only lines of the "Calculated Thresholds" box: the cutoffs the filter applies, from the design matrix by the
# same calculation as the filter (`missingValueCutoffs`), worded as the applied result text. A NULL input (the browser has not
# sent it yet) is waited for; a cleared or invalid entry gets the message.
buildProteinIntensityThresholdPreview <- function(designMatrix, minRepsPerGroup, minGroups) {
  count <- function(value, name) {
    if (is.null(value)) shiny::req(FALSE)
    number <- suppressWarnings(as.numeric(value))
    if (length(number) != 1L || is.na(number) || !is.finite(number) || number < 1L || number != floor(number)) {
      stop(sprintf("%s must be a positive integer.", name), call. = FALSE)
    }
    as.integer(number)
  }
  shiny::req(designMatrix)
  cutoffs <- missingValueCutoffs(designMatrix, count(minRepsPerGroup, "Min replicates per group"),
    count(minGroups, "Min groups"))
  list(
    groupwiseText = sprintf("Groupwise %% cutoff: %.3f%% (calculated)", cutoffs$groupwise_cutoff),
    maxGroupsText = sprintf("Max groups %% cutoff: %.3f%% (calculated)", cutoffs$max_groups_cutoff)
  )
}

bindProteinIntensityFilterPlot <- function(output, proteinIntensityFilterPlot, plotIdentity = NULL) {
  output$protein_intensity_filter_plot <- if (is.null(plotIdentity)) renderPlot({
    req(proteinIntensityFilterPlot())
    grid.draw(proteinIntensityFilterPlot())
  }) else renderPlot({
    req(proteinIntensityFilterPlot())
    grid.draw(proteinIntensityFilterPlot())
  }, alt = function() plotIdentity())
}

mod_prot_qc_protein_intensity_server <- function(id, workflow_data, experiment_paths = NULL, omic_type, experiment_label) {
  shiny::moduleServer(id, function(input, output, session) {
    
    protein_intensity_filter_plot <- shiny::reactiveVal(NULL)
    protein_intensity_filter_plot_identity <- shiny::reactiveVal("Protein intensity filtering summary")
    dropOmicQcOnRestart(workflow_data, output, "protein_qc-intensity_filter", list(protein_intensity_filter_plot), "protein_intensity_filter_results") # G3-01, G1-07
    protein_intensity_filter_plot_value <- protein_intensity_filter_plot

    # KIT-015: the managed worker when the session carries a managed application (KIT-008 pattern), else the
    # same registered declaration in process.
    managed_step <- installWorkflowManagedStep(session, input, workflow_data, "protein_intensity_filter",
      publication = list(experiment_label = experiment_label, experiment_paths = experiment_paths, omic_type = omic_type),
      ui = list(text = "protein_intensity_filter_results", plot = "protein_intensity_filter_plot", ack = "workflow_ack", notification = "protein_intensity_filter_working",
        label = "protein intensity filter", step_label = "11_protein_intensity_filtered", plot_identity = protein_intensity_filter_plot_identity),
      deliver = function(result) updateProteinIntensityFilterOutputs(output = output, proteinIntensityFilterPlot = protein_intensity_filter_plot_value, intensityFilterResult = result,
        omicType = omic_type, experimentLabel = experiment_label),
      read_result = readManagedProteinResult)
    
    # Step 3: Protein Intensity Filter (chunks 20+21 combined)
    shiny::observeEvent(input$apply_protein_intensity_filter, {
      if (!is.null(workflowSessionApplication(session))) {
        if (!protQcManagedApplyAllowed(workflow_data, "protein intensity filter", "protein_intensity_filtered", managed_step)) return(invisible(NULL)) # KIT-182, KIT-279
        managed_step$apply(qcWithBusControls(list(strict_mode = isTRUE(input$use_strict_mode), min_reps_per_group = input$min_reps_per_group,
          min_groups = input$min_groups, proteins_intensity_cutoff_percentile = input$proteins_intensity_cutoff_percentile), workflow_data))
        return(invisible(NULL))
      }
      runProteinIntensityFilterApplyObserver(
        workflowData = workflow_data,
        useStrictMode = isTRUE(input$use_strict_mode),
        minRepsPerGroup = input$min_reps_per_group,
        minGroups = input$min_groups,
        intensityCutoffPercentile = input$proteins_intensity_cutoff_percentile,
        output = output,
        proteinIntensityFilterPlot = protein_intensity_filter_plot,
        omicType = omic_type,
        experimentLabel = experiment_label
      )
    })
    
    # Revert Protein Intensity Filter
    installQcUndoGuard(input, "revert_protein_intensity_filter", workflow_data, undo = function() {
      managed_step$cancel("reverted")
      runProteinIntensityFilterRevertObserver(
        workflowData = workflow_data,
        output = output
      )
    })

    # The "Calculated Thresholds" box has two text outputs; without a renderer they stay in the busy state for good.
    threshold_design <- shiny::reactive({
      workflow_data$state_update_trigger
      workflow_data$qc_params
      readProteinIntensityDesignMatrix(workflow_data)
    })
    threshold_preview <- shiny::reactive(buildProteinIntensityThresholdPreview(threshold_design(), input$min_reps_per_group,
      input$min_groups))
    output$calculated_groupwise_percent <- shiny::renderText(threshold_preview()$groupwiseText)
    output$calculated_max_groups_percent <- shiny::renderText(threshold_preview()$maxGroupsText)

    bindProteinIntensityFilterPlot(
      output = output,
      proteinIntensityFilterPlot = protein_intensity_filter_plot,
      plotIdentity = protein_intensity_filter_plot_identity
    )
  })
}
