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

#' @title Peptide Replicate Filter Module
#'
#' @description A Shiny module for applying the replicate filter.
#'
#' @name mod_prot_qc_peptide_replicate
#' @param id,workflowData,logInfoFn Runtime inputs used by this function; see the usage section for accepted values.
NULL

#' @rdname mod_prot_qc_peptide_replicate
#' @export
#' @importFrom shiny NS tagList tabPanel br fluidRow column wellPanel h4 p hr textInput helpText div actionButton verbatimTextOutput plotOutput
mod_prot_qc_peptide_replicate_ui <- function(id) {
  ns <- shiny::NS(id)

  protQcStepTab(ns, "Replicate Filter",
    apply = shiny::actionButton(ns("apply_replicate_filter"), "Apply Filter", class = "btn-primary"),
    undo = shiny::actionButton(ns("revert_replicate"), "Undo last step", class = "btn-warning"),
    settings = shiny::tagList(
      shiny::h4("Replicate Filter"),
      shiny::p("Removes a peptide unless, in at least one replicate group, it was measured in two or more runs."),
      shiny::p(paste("With the column 'group', the runs of one condition form a group. With 'replicates', runs with the",
        "same replicate number form one group, also when they belong to different conditions.")),
      # True of the column 'group' and other condition columns, not of replicate numbers.
      shiny::conditionalPanel("input.replicate_group_column != 'replicates'", ns = ns,
        shiny::p(paste("With the start values this step normally removes nothing after the Intensity Filter, because that",
          "filter already asks for 2 runs in a condition, so '0 removed' is expected."))),
      shiny::selectInput(ns("replicate_group_column"), "Replicate Group Column",
        choices = "group", selected = "group", width = "100%", selectize = FALSE),
      protQcFold(
        shiny::helpText("The peptide is counted per protein group and stripped sequence."),
        shiny::helpText("Singleton observations in other groups remain when the feature is supported in at least one group (default column: 'group')."))
    ),
    results = "replicate_results", plot = "replicate_plot", look = protQcLookForDrop())
}

#' The design column the Replicate Filter's box holds: the one an applied or saved step was run with, else the
#' project's configuration, else "group". A step that was run and names none was run with "replicates", the start value
#' of the versions that did not record it.
#' @param config The project's configuration list. @param qcParams The session's QC settings. @param applied Whether
#'   the step is in the history. @param start What a project that holds no column gets.
#' @noRd
protQcReplicateColumn <- function(config, qcParams, applied = FALSE, start = "group") {
  entered <- function(x) if (length(x) == 1L && !is.na(x) && nzchar(trimws(x))) as.character(x)
  recorded <- entered(qcParams$peptide_qc$replicate_filter$replicate_group_column)
  if (isTRUE(applied)) return(recorded %||% "replicates")
  section <- config$removePeptidesWithOnlyOneReplicate
  recorded %||% entered(section$replicate_group_column) %||% entered(section$grouping_variable) %||% start
}

#' @rdname mod_prot_qc_peptide_replicate
#' @export
#' @importFrom shiny moduleServer reactiveVal observeEvent req showNotification removeNotification renderText renderPlot
#' @importFrom logger log_info log_error
#' @importFrom grid grid.draw
runPeptideReplicateRevertStep <- function(workflowData,
                                          logInfoFn = logger::log_info) {
  history <- diaStateHistory(workflowData$state_manager)
  if (length(history) <= 1) {
    stop("There is no earlier step to go back to.")
  }

  previousState <- history[length(history) - 1]
  revertedS4 <- selectDIAStateReference(workflowData$state_manager, previousState)
  logInfoFn(paste("Reverted replicate filter to", previousState))

  list(
    previousState = previousState,
    revertedS4 = revertedS4,
    resultText = qcUndoDoneText(previousState)
  )
}

runPeptideReplicateRevertObserver <- function(workflowData,
                                              output,
                                              runRevertStepFn = runPeptideReplicateRevertStep,
                                              renderTextFn = shiny::renderText,
                                              showNotificationFn = shiny::showNotification,
                                              logErrorFn = logger::log_error) {
  withDIAStateScope(getDIAActiveManager(), function() {
  tryCatch({
    revertResult <- runRevertStepFn(workflowData = workflowData)
    output$replicate_results <- renderPeptideQcResultText(revertResult$resultText, renderTextFn)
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

.peptideReplicateSummaryFromObject <- function(object) {
  if (!base::isS4(object) || !"args" %in% methods::slotNames(object)) {
    return(NULL)
  }
  object@args$removePeptidesWithOnlyOneReplicate$filter_summary
}

runPeptideReplicateApplyStep <- function(workflowData,
                                         replicateGroupColumn,
                                         removePeptidesWithOnlyOneReplicateFn = removePeptidesWithOnlyOneReplicate,
                                         logInfoFn = logger::log_info,
                                         nowFn = Sys.time) {
  runDIAReferencePeptideGroups(workflowData, "removePeptidesWithOnlyOneReplicate",
    qcWithBusControls(list(replicate_group_column = replicateGroupColumn), workflowData), "replicate_filtered", "Applied distinct-run replicate support filter (supported in any group)")
}

updatePeptideReplicateOutputs <- function(output,
                                          replicatePlot,
                                          replicateResult,
                                          omicType,
                                          experimentLabel,
                                          renderTextFn = shiny::renderText,
                                          updateProteinFilteringFn = updateProteinFiltering, projectDirs = NULL) {
  output$replicate_results <- renderPeptideQcResultText(replicateResult$resultText, renderTextFn)

  plot_arguments <- list(
    data = replicateResult$filteringSummary %||% replicateResult$filteredS4@peptide_data,
    step_name = "7_replicate_filtered",
    omic_type = omicType,
    experiment_label = experimentLabel,
    return_grid = TRUE,
    overwrite = TRUE
  )
  if (!is.null(projectDirs)) plot_arguments$project_dirs <- projectDirs
  plotGrid <- if (!is.null(replicateResult$stateReference)) {
    publishDIAQvalueOutput(getDIAActiveManager(), replicateResult, plot_arguments, updateProteinFilteringFn)
  } else do.call(updateProteinFilteringFn, plot_arguments)
  replicatePlot(plotGrid)

  invisible(plotGrid)
}

runPeptideReplicateApplyObserver <- function(workflowData,
                                             replicateGroupColumn,
                                             output,
                                             replicatePlot,
                                             omicType,
                                             experimentLabel,
                                             runApplyStepFn = runPeptideReplicateApplyStep,
                                             updateOutputsFn = updatePeptideReplicateOutputs,
                                             showNotificationFn = shiny::showNotification,
                                             removeNotificationFn = shiny::removeNotification,
                                             logInfoFn = logger::log_info,
                                             logErrorFn = logger::log_error, experimentPaths = NULL) {
  withDIAStateScope(getDIAActiveManager(), function() {
  showNotificationFn(
    "Applying replicate filter...",
    id = "replicate_working",
    duration = NULL
  )

  tryCatch({
    replicateResult <- runApplyStepFn(
      workflowData = workflowData,
      replicateGroupColumn = replicateGroupColumn
    )

    output_arguments <- list(
      output = output,
      replicatePlot = replicatePlot,
      replicateResult = replicateResult,
      omicType = omicType,
      experimentLabel = experimentLabel
    )
    if (!is.null(experimentPaths)) {
      output_arguments$projectDirs <- stats::setNames(
        list(experimentPaths), paste(omicType, experimentLabel, sep = "_")
      )
    }
    plotGrid <- do.call(updateOutputsFn, output_arguments)

    logInfoFn("Replicate filter applied successfully")
    removeNotificationFn("replicate_working")
    showNotificationFn("Replicate filter applied successfully", type = "message")

    list(
      status = "success",
      replicateResult = replicateResult,
      plotGrid = plotGrid
    )
  }, error = function(e) {
    errorMessage <- paste("Error applying replicate filter:", e$message)
    logErrorFn(errorMessage)
    showQcApplyFailure(e, errorMessage, showNotificationFn) # G3-20
    removeNotificationFn("replicate_working")

    list(
      status = "error",
      errorMessage = errorMessage
    )
  })
  })
}

mod_prot_qc_peptide_replicate_server <- function(id, workflow_data, omic_type, experiment_label, experiment_paths = NULL) {
  shiny::moduleServer(id, function(input, output, session) {
    
    replicate_plot <- shiny::reactiveVal(NULL)
    replicate_plot_identity <- shiny::reactiveVal("Peptide replicate support filtering summary")
    dropOmicQcOnRestart(workflow_data, output, "peptide_qc-replicate_filter", list(replicate_plot), "replicate_results") # G3-01, G1-07

    # KIT-014: the managed worker when the session carries a managed application (KIT-008 pattern), else the
    # same registered declaration in process.
    managed_step <- installWorkflowManagedStep(session, input, workflow_data, "peptide_replicate_filter",
      publication = list(experiment_label = experiment_label, experiment_paths = experiment_paths, omic_type = omic_type),
      ui = list(text = "replicate_results", plot = "replicate_plot", ack = "workflow_ack", notification = "replicate_working",
        label = "peptide replicate filter", step_label = "7_replicate_filtered", plot_identity = replicate_plot_identity),
      deliver = function(result) {
        arguments <- list(output = output, replicatePlot = replicate_plot, replicateResult = result, omicType = omic_type, experimentLabel = experiment_label)
        if (!is.null(experiment_paths)) arguments$projectDirs <- stats::setNames(list(experiment_paths),
          paste(omic_type, experiment_label, sep = "_"))
        do.call(updatePeptideReplicateOutputs, arguments)
      })
    
    # Step 6: Replicate Filter (chunk 15)
    # G1-32 (S-8): on DIA, asked before going on without the Q-value limit.
    ask_qvalue <- installQcQvalueQuestion(input, session, workflow_data, "replicate_without_qvalue",
      "^peptide_replicate_filter$")
    shiny::observeEvent(input$apply_replicate_filter, {
      # With the column 'group' the filter reads no replicate number.
      if (!identical(input$replicate_group_column, "group") &&
            refuseMissingReplicateNumber(workflow_data$state_manager)) return(invisible(NULL))
      ask_qvalue(function() {
        if (!is.null(workflowSessionApplication(session))) {
          if (!protQcManagedApplyAllowed(workflow_data, "peptide replicate filter", "replicate_filtered", managed_step, head = FALSE)) return(invisible(NULL)) # KIT-279
          managed_step$apply(qcWithBusControls(list(replicate_group_column = input$replicate_group_column), workflow_data)) # KIT-312
          return(invisible(NULL))
        }
        apply_arguments <- list(
          workflowData = workflow_data,
          replicateGroupColumn = input$replicate_group_column,
          output = output,
          replicatePlot = replicate_plot,
          omicType = omic_type,
          experimentLabel = experiment_label
        )
        if (!is.null(experiment_paths)) apply_arguments$experimentPaths <- experiment_paths
        do.call(runPeptideReplicateApplyObserver, apply_arguments)
      })
    })

    # Revert Replicate Filter
    installQcUndoGuard(input, "revert_replicate", workflow_data, undo = function() {
      managed_step$cancel("reverted")
      runPeptideReplicateRevertObserver(
        workflowData = workflow_data,
        output = output
      )
    })
    
    # Render replicate filter plot
    output$replicate_plot <- shiny::renderPlot({
      shiny::req(replicate_plot())
      grid::grid.draw(replicate_plot())
    }, alt = function() replicate_plot_identity())
  })
}
