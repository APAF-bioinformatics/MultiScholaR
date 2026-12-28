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

#' @title Peptide Imputation Module
#'
#' @description A Shiny module for applying missing value imputation.
#'
#' @name mod_prot_qc_peptide_impute
#' @param id,imputed_s4,proportion_missing_values,exclusion_column Runtime inputs used by this function; see the usage section for accepted values.
NULL

#' @rdname mod_prot_qc_peptide_impute
#' @export
#' @importFrom shiny NS tagList tabPanel br fluidRow column wellPanel h4 p hr numericInput textInput helpText div actionButton verbatimTextOutput plotOutput
mod_prot_qc_peptide_impute_ui <- function(id) {
  ns <- shiny::NS(id)
  
  shiny::tabPanel(
    "Imputation",
    shiny::br(),
    shiny::fluidRow(
      shiny::column(4,
        shiny::wellPanel(
          shiny::h4("Imputation"),
          shiny::p("Impute missing values using technical replicate averages."),
          shiny::hr(),
          
          shiny::numericInput(ns("proportion_missing_values"), 
            "Max Proportion Missing", 
            value = 0.5, min = 0.1, max = 1.0, step = 0.1,
            width = "100%"
          ),
          # KIT-049: the replicate-mean imputation is optional; skipping keeps missing values for IQ.
          shiny::checkboxInput(ns("skip_imputation"), "Skip imputation (keep missing values for IQ)", value = FALSE),
          shiny::helpText("A peptide is eligible when its missing fraction is less than or equal to this value (default: 0.5)."),
          shiny::textInput(
            ns("exclusion_column"),
            "Design exclusion flag column (optional)",
            value = "",
            width = "100%"
          ),
          shiny::helpText("Optional design column containing explicit TRUE/FALSE flags. Sample names are never excluded by pattern by default."),
          
          shiny::hr(),
          shiny::div(
            shiny::actionButton(ns("apply_imputation"), "Apply Imputation", 
              class = "btn-primary", width = "48%"),
            shiny::actionButton(ns("revert_imputation"), "Undo last step", 
              class = "btn-warning", width = "48%", style = "margin-left: 4%")
          )
        )
      ),
      shiny::column(8,
        shiny::verbatimTextOutput(ns("imputation_results")),
        shiny::br(),
        shinyjqui::jqui_resizable(
          shiny::plotOutput(ns("imputation_plot"), height = "800px", width = "100%")
        )
      )
    )
  )
}

runPeptideImputationStep <- function(workflow_data,
                                     proportionMissingValues,
                                     exclusionColumn = NULL,
                                     updateConfigParameterFn = updateConfigParameter,
                                     skipImputation = FALSE) {
  parameters <- list(proportion_missing_values = proportionMissingValues, exclusion_column = exclusionColumn)
  if (isTRUE(skipImputation)) parameters$skip <- TRUE
  return(runDIAReferencePeptideGroups(workflow_data, "peptideMissingValueImputation", parameters, "imputed",
    if (isTRUE(skipImputation)) "Missing value imputation skipped by user (missing values kept for IQ)" else
      "Applied missing value imputation using technical replicates"))
}

runPeptideImputationRevertStep <- function(workflow_data) {
  history <- diaStateHistory(workflow_data$state_manager)
  if (length(history) <= 1) {
    stop("There is no earlier step to go back to.")
  }

  previousState <- history[length(history) - 1]
  revertedS4 <- selectDIAStateReference(workflow_data$state_manager, previousState)
  logger::log_info(paste("Reverted imputation to", previousState))

  list(
    previousState = previousState,
    revertedS4 = revertedS4,
    resultText = qcUndoDoneText(previousState)
  )
}

updatePeptideImputationOutputs <- function(output, imputationPlot, imputationResult, omicType, experimentLabel, projectDirs = NULL) {
  output$imputation_results <- renderPeptideQcResultText(imputationResult$resultText, renderText)

  plot_arguments <- list(
    data = imputationResult$filteringSummary %||% imputationResult$imputedS4@peptide_data,
    step_name = "8_imputed",
    omic_type = omicType,
    experiment_label = experimentLabel,
    return_grid = TRUE,
    overwrite = TRUE
  )
  if (!is.null(projectDirs)) plot_arguments$project_dirs <- projectDirs
  plotGrid <- if (!is.null(imputationResult$stateReference)) {
    publishDIAQvalueOutput(getDIAActiveManager(), imputationResult, plot_arguments, updateProteinFiltering)
  } else do.call(updateProteinFiltering, plot_arguments)
  imputationPlot(plotGrid)

  invisible(plotGrid)
}

runPeptideImputationApplyObserver <- function(workflow_data,
                                              proportionMissingValues,
                                              output,
                                              imputationPlot,
                                              omicType,
                                              experimentLabel,
                                              exclusionColumn = NULL,
                                              skipImputation = FALSE,
                                              runImputationStepFn = runPeptideImputationStep,
                                              updateOutputsFn = updatePeptideImputationOutputs,
                                              showNotificationFn = shiny::showNotification,
                                              removeNotificationFn = shiny::removeNotification,
                                              logInfoFn = logger::log_info,
                                              logErrorFn = logger::log_error, experimentPaths = NULL) {
  withDIAStateScope(getDIAActiveManager(), function() {
  showNotificationFn(
    "Applying missing value imputation...",
    id = "imputation_working",
    duration = NULL
  )

  tryCatch({
    run_arguments <- list(
      workflow_data = workflow_data,
      proportionMissingValues = proportionMissingValues
    )
    if (!is.null(exclusionColumn) && length(exclusionColumn) > 0L &&
        !is.na(exclusionColumn[[1L]]) && nzchar(trimws(as.character(exclusionColumn[[1L]])))) {
      run_arguments$exclusionColumn <- exclusionColumn
    }
    if (isTRUE(skipImputation)) run_arguments$skipImputation <- TRUE
    imputationResult <- do.call(runImputationStepFn, run_arguments)

    output_arguments <- list(
      output = output,
      imputationPlot = imputationPlot,
      imputationResult = imputationResult,
      omicType = omicType,
      experimentLabel = experimentLabel
    )
    if (!is.null(experimentPaths)) {
      output_arguments$projectDirs <- stats::setNames(
        list(experimentPaths), paste(omicType, experimentLabel, sep = "_")
      )
    }
    plotGrid <- do.call(updateOutputsFn, output_arguments)

    logInfoFn("Missing value imputation applied successfully")
    removeNotificationFn("imputation_working")
    skipNotice <- qcSkipNotice("Missing value imputation", imputationResult$resultText)
    showNotificationFn(
      skipNotice %||% "Missing value imputation applied successfully",
      type = "message"
    )

    list(
      status = "success",
      imputationResult = imputationResult,
      plotGrid = plotGrid
    )
  }, error = function(e) {
    errorMessage <- paste("Error applying missing value imputation:", e$message)
    logErrorFn(errorMessage)
    showQcApplyFailure(e, errorMessage, showNotificationFn) # G3-20
    removeNotificationFn("imputation_working")

    list(
      status = "error",
      errorMessage = errorMessage
    )
  })
  })
}

runPeptideImputationRevertObserver <- function(workflow_data,
                                               output,
                                               runRevertStepFn = runPeptideImputationRevertStep,
                                               renderTextFn = shiny::renderText,
                                               showNotificationFn = shiny::showNotification,
                                               logErrorFn = logger::log_error) {
  withDIAStateScope(getDIAActiveManager(), function() {
  tryCatch({
    revertResult <- runRevertStepFn(workflow_data = workflow_data)
    output$imputation_results <- renderPeptideQcResultText(revertResult$resultText, renderTextFn)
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

bindPeptideImputationPlot <- function(output, imputationPlot, plotIdentity = NULL) {
  output$imputation_plot <- if (is.null(plotIdentity)) renderPlot({
    req(imputationPlot())
    grid.draw(imputationPlot())
  }) else renderPlot({
    req(imputationPlot())
    grid.draw(imputationPlot())
  }, alt = function() plotIdentity())
}

mod_prot_qc_peptide_impute_server <- function(id, workflow_data, omic_type, experiment_label, experiment_paths = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    
    imputation_plot <- shiny::reactiveVal(NULL)
    imputation_plot_identity <- shiny::reactiveVal("Missing value imputation summary")
    dropOmicQcOnRestart(workflow_data, output, "peptide_qc-imputation", list(imputation_plot), "imputation_results") # G3-01, G1-07

    # KIT-014: the managed worker when the session carries a managed application (KIT-008 pattern), else the
    # same registered declaration in process.
    managed_step <- installWorkflowManagedStep(session, input, workflow_data, "peptide_imputation",
      publication = list(experiment_label = experiment_label, experiment_paths = experiment_paths, omic_type = omic_type),
      ui = list(text = "imputation_results", plot = "imputation_plot", ack = "workflow_ack", notification = "imputation_working",
        label = "missing value imputation", step_label = "8_imputed", plot_identity = imputation_plot_identity),
      deliver = function(result) {
        arguments <- list(output = output, imputationPlot = imputation_plot, imputationResult = result, omicType = omic_type, experimentLabel = experiment_label)
        if (!is.null(experiment_paths)) arguments$projectDirs <- stats::setNames(list(experiment_paths),
          paste(omic_type, experiment_label, sep = "_"))
        do.call(updatePeptideImputationOutputs, arguments)
      })
    
    # Step 7: Missing Value Imputation (chunk 16)
    # G1-32 (S-8): on DIA, asked before going on without the Q-value limit.
    ask_qvalue <- installQcQvalueQuestion(input, session, workflow_data, "imputation_without_qvalue",
      "^peptide_imputation$")
    shiny::observeEvent(input$apply_imputation, {
      shiny::req(workflow_data$state_manager)
      # a skipped imputation joins nothing
      if (!isTRUE(input$skip_imputation) && refuseMissingReplicateNumber(workflow_data$state_manager)) return(invisible(NULL))
      ask_qvalue(function() {
        if (!is.null(workflowSessionApplication(session))) {
          if (!protQcManagedApplyAllowed(workflow_data, "missing value imputation", "imputed", managed_step, head = FALSE)) return(invisible(NULL)) # KIT-279
          parameters <- list(proportion_missing_values = input$proportion_missing_values)
          exclusion <- input$exclusion_column
          if (!is.null(exclusion) && length(exclusion) > 0L && !is.na(exclusion[[1L]]) &&
              nzchar(trimws(as.character(exclusion[[1L]])))) parameters$exclusion_column <- trimws(as.character(exclusion[[1L]]))
          if (isTRUE(input$skip_imputation)) parameters$skip <- TRUE
          managed_step$apply(parameters)
          return(invisible(NULL))
        }

        apply_arguments <- list(
          workflow_data = workflow_data,
          proportionMissingValues = input$proportion_missing_values,
          output = output,
          imputationPlot = imputation_plot,
          omicType = omic_type,
          experimentLabel = experiment_label
        )
        if (!is.null(input$exclusion_column) && length(input$exclusion_column) > 0L &&
            !is.na(input$exclusion_column[[1L]]) &&
            nzchar(trimws(as.character(input$exclusion_column[[1L]])))) {
          apply_arguments$exclusionColumn <- input$exclusion_column
        }
        if (!is.null(experiment_paths)) apply_arguments$experimentPaths <- experiment_paths
        if (isTRUE(input$skip_imputation)) apply_arguments$skipImputation <- TRUE
        do.call(runPeptideImputationApplyObserver, apply_arguments)
      })
    })

    # Revert Imputation
    installQcUndoGuard(input, "revert_imputation", workflow_data, undo = function() {
      managed_step$cancel("reverted")
      runPeptideImputationRevertObserver(
        workflow_data = workflow_data,
        output = output
      )
    })
    
    bindPeptideImputationPlot(output = output, imputationPlot = imputation_plot, plotIdentity = imputation_plot_identity)
  })
}
