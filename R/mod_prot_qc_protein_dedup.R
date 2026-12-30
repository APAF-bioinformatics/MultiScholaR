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

#' @title Protein Duplicate Removal Module
#'
#' @description A Shiny module for removing duplicate proteins.
#'
#' @name mod_prot_qc_protein_dedup
#' @param id,workflowData,aggregationMethod,aggregationResolverFn,logInfoFn Runtime inputs used by this function; see the usage section for accepted values.
NULL

#' @rdname mod_prot_qc_protein_dedup
#' @export
#' @importFrom shiny NS tagList tabPanel br fluidRow column wellPanel h4 p hr selectInput helpText div actionButton verbatimTextOutput plotOutput
mod_prot_qc_protein_dedup_ui <- function(id) {
  ns <- shiny::NS(id)

  protQcStepTab(ns, "Duplicate Removal",
    apply = shiny::actionButton(ns("apply_duplicate_removal"), "Remove Duplicates", class = "btn-primary"),
    undo = shiny::actionButton(ns("revert_duplicate_removal"), "Undo last step", class = "btn-warning"),
    settings = shiny::tagList(
      shiny::h4("Duplicate Removal"),
      shiny::p("If no protein ID occurs twice in your table, this step changes nothing."),
      shiny::selectInput(ns("duplicate_aggregation_method"), "Aggregation Method",
        choices = c("mean", "median", "max"), selected = "mean", width = "100%"),
      # an earlier max, min or sum run: in view, above the fold so that it does not read as its answer
      shiny::uiOutput(ns("duplicate_missing_note")),
      protQcFold(
        shiny::helpText("Rows that share the same protein ID are combined into one, using the method above (default: mean)."))
    ),
    results = "duplicate_removal_results", plot = "duplicate_removal_plot", look = protQcLookForDrop())
}

#' Whether a protein ID occurs on more than one row of the protein table in use, by the test the step itself applies;
#' NA when the table cannot be read.
#' @noRd
protQcDuplicatesLeft <- function(workflowData) {
  manager <- workflowData$state_manager
  tryCatch(withDIAStateScope(manager, function() {
    object <- readDIAReferenceProteinObject(manager, getDIAStateReference(manager))
    key <- if ("protein_id_column" %in% methods::slotNames(object) && !is.null(object@protein_id_column) &&
      nzchar(object@protein_id_column)) object@protein_id_column else "Protein.Ids"
    ids <- object@protein_quant_table[[key]]
    if (is.null(ids)) NA else anyDuplicated(ids) > 0L
  }), error = function(e) {
    logger::log_warn(logger::skip_formatter(paste("Duplicate IDs could not be checked:", conditionMessage(e))))
    NA
  })
}

#' @rdname mod_prot_qc_protein_dedup
#' @export
#' @importFrom shiny moduleServer reactiveVal observeEvent req showNotification removeNotification renderText renderPlot
#' @importFrom logger log_info log_error
#' @importFrom grid grid.draw
runProteinDuplicateRemovalStep <- function(workflowData,
                                          aggregationMethod,
                                          aggregationResolverFn = base::get,
                                          logInfoFn = logger::log_info) {
  assertProtQcHeadNotNormalised(workflowData) # KIT-182 (VAL-91 D1)
  pending <- if (identical(workflowData$state_manager$current_state, "duplicates_removed"))
    resumeDIAProteinAction(workflowData, "duplicates_removed") else NULL
  if (!is.null(pending)) return(pending)
  assertQcStepNotApplied(workflowData, "duplicates_removed") # KIT-279 (VAL-359 (1))
  # KIT-015: an unmanaged launch runs the registered declaration in process with its production variant.
  entry <- workflowActionSpec("protein_duplicate_removal")
  parameters <- list(aggregation_method = aggregationMethod)
  validateWorkflowActionParameters(entry$name, parameters, workflowExecutionPolicy(FALSE), resolved = FALSE)
  value <- computeDIAReferenceProteinDuplicateRemoval(workflowData$state_manager, getDIAStateReference(workflowData$state_manager),
    parameters, variant = entry$default_variant, aggregation_resolver = aggregationResolverFn)
  return(finishDIAReferenceProteinStep(workflowData, value))
}

updateProteinDuplicateRemovalOutputs <- function(output,
                                                 duplicateRemovalPlot,
                                                 duplicateRemovalResult,
                                                 omicType,
                                                 experimentLabel,
                                                 renderTextFn = shiny::renderText,
                                                 updateProteinFilteringFn = updateProteinFiltering) {
  output$duplicate_removal_results <- renderPeptideQcResultText(duplicateRemovalResult$resultText, renderTextFn)

  plotGrid <- publishDIAProteinProgress(duplicateRemovalResult, "12_duplicates_removed", omicType,
    experimentLabel, updateProteinFilteringFn, duplicateRemovalResult$deduplicatedS4)
  duplicateRemovalPlot(plotGrid)

  invisible(plotGrid)
}

runProteinDuplicateRemovalApplyObserver <- function(workflowData,
                                                    aggregationMethod,
                                                    output,
                                                    duplicateRemovalPlot,
                                                    omicType,
                                                    experimentLabel,
                                                    runApplyStepFn = runProteinDuplicateRemovalStep,
                                                    updateOutputsFn = updateProteinDuplicateRemovalOutputs,
                                                    showNotificationFn = shiny::showNotification,
                                                    removeNotificationFn = shiny::removeNotification,
                                                    logInfoFn = logger::log_info,
                                                    logErrorFn = logger::log_error) {
  withDIAStateScope(getDIAActiveManager(), function() {
  showNotificationFn(
    "Removing duplicate proteins...",
    id = "duplicate_removal_working",
    duration = NULL
  )

  tryCatch({
    duplicateRemovalResult <- runApplyStepFn(
      workflowData = workflowData,
      aggregationMethod = aggregationMethod
    )

    plotGrid <- updateOutputsFn(
      output = output,
      duplicateRemovalPlot = duplicateRemovalPlot,
      duplicateRemovalResult = duplicateRemovalResult,
      omicType = omicType,
      experimentLabel = experimentLabel
    )

    logInfoFn("Duplicate protein removal completed successfully")
    removeNotificationFn("duplicate_removal_working")
    showNotificationFn(
      "Duplicate protein removal completed successfully",
      type = "message"
    )

    list(
      status = "success",
      duplicateRemovalResult = duplicateRemovalResult,
      plotGrid = plotGrid
    )
  }, error = function(e) {
    errorMessage <- paste("Error removing duplicate proteins:", e$message)
    logErrorFn(errorMessage)
    showQcApplyFailure(e, errorMessage, showNotificationFn) # G3-20
    removeNotificationFn("duplicate_removal_working")

    list(
      status = "error",
      errorMessage = errorMessage
    )
  })
  })
}

runProteinDuplicateRemovalRevertStep <- function(workflowData) {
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

runProteinDuplicateRemovalRevertObserver <- function(workflowData,
                                                     output,
                                                     runRevertStepFn = runProteinDuplicateRemovalRevertStep,
                                                     renderTextFn = shiny::renderText,
                                                     showNotificationFn = shiny::showNotification,
                                                     logInfoFn = logger::log_info,
                                                     logErrorFn = logger::log_error) {
  withDIAStateScope(getDIAActiveManager(), function() {
  tryCatch({
    revertResult <- runRevertStepFn(workflowData = workflowData)
    output$duplicate_removal_results <- renderPeptideQcResultText(revertResult$resultText, renderTextFn)
    logInfoFn(paste("Reverted duplicate removal to", revertResult$previousState))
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

bindProteinDuplicateRemovalPlot <- function(output, duplicateRemovalPlot, plotIdentity = NULL) {
  output$duplicate_removal_plot <- if (is.null(plotIdentity)) renderPlot({
    req(duplicateRemovalPlot())
    grid.draw(duplicateRemovalPlot())
  }) else renderPlot({
    req(duplicateRemovalPlot())
    grid.draw(duplicateRemovalPlot())
  }, alt = function() plotIdentity())
}

#' The card's sentence for a Duplicate Removal recorded before missing values were kept (`reportDuplicateMissingNote`),
#' read again when the steps of the project change (a load, a run, an Undo).
#' @noRd
registerProteinDuplicateMissingNote <- function(output, session, workflow_data) {
  # a stand-in session (the module's plain-list test double) can hold no poll
  if (!inherits(session, "session_proxy") && !inherits(session, "ShinySession")) return(invisible(NULL))
  history <- function() paste(tryCatch(diaStateHistory(workflow_data$state_manager), error = function(e) character()),
    collapse = "|")
  steps <- shiny::reactivePoll(1000, session, history, history)
  output$duplicate_missing_note <- shiny::renderUI({
    steps()
    manager <- workflow_data$state_manager
    if (!inherits(manager, "DIAStateAdapter")) return(NULL)
    note <- tryCatch(reportDuplicateMissingNote(reportRecordFacts(
      withWorkflowStateScope(manager, function() buildWorkflowAnalysisRecord(manager)))), error = function(e) {
      logger::log_warn(logger::skip_formatter(paste("The duplicate removal record could not be read:",
        conditionMessage(e))))
      NULL
    })
    if (!is.null(note)) shiny::p(shiny::strong(note))
  })
}

mod_prot_qc_protein_dedup_server <- function(id, workflow_data, experiment_paths = NULL, omic_type, experiment_label) {
  shiny::moduleServer(id, function(input, output, session) {
    
    duplicate_removal_plot <- shiny::reactiveVal(NULL)
    duplicate_removal_plot_identity <- shiny::reactiveVal("Duplicate protein removal summary")
    dropOmicQcOnRestart(workflow_data, output, "protein_qc-duplicate_removal", list(duplicate_removal_plot), "duplicate_removal_results") # G3-01, G1-07
    duplicate_removal_plot_value <- duplicate_removal_plot
    registerProteinDuplicateMissingNote(output, session, workflow_data)

    # KIT-015: the managed worker when the session carries a managed application (KIT-008 pattern), else the
    # same registered declaration in process.
    managed_step <- installWorkflowManagedStep(session, input, workflow_data, "protein_duplicate_removal",
      publication = list(experiment_label = experiment_label, experiment_paths = experiment_paths, omic_type = omic_type),
      ui = list(text = "duplicate_removal_results", plot = "duplicate_removal_plot", ack = "workflow_ack", notification = "duplicate_removal_working",
        label = "duplicate protein removal", step_label = "12_duplicates_removed", plot_identity = duplicate_removal_plot_identity),
      deliver = function(result) updateProteinDuplicateRemovalOutputs(output = output, duplicateRemovalPlot = duplicate_removal_plot_value, duplicateRemovalResult = result,
        omicType = omic_type, experimentLabel = experiment_label),
      read_result = readManagedProteinResult)
    
    # Step 4: Duplicate Protein Removal (chunk 22)
    apply_step <- function() {
      if (!is.null(workflowSessionApplication(session))) {
        if (!protQcManagedApplyAllowed(workflow_data, "duplicate protein removal", "duplicates_removed", managed_step)) return(invisible(NULL)) # KIT-182, KIT-279
        managed_step$apply(list(aggregation_method = input$duplicate_aggregation_method))
        return(invisible(NULL))
      }
      runProteinDuplicateRemovalApplyObserver(
        workflowData = workflow_data,
        aggregationMethod = input$duplicate_aggregation_method,
        output = output,
        duplicateRemovalPlot = duplicate_removal_plot,
        omicType = omic_type,
        experimentLabel = experiment_label
      )
    }
    shiny::observeEvent(input$apply_duplicate_removal, {
      workflow_data$prot_qc_dedup_unpressed <- FALSE
      apply_step()
    })
    # LFQ and TMT: where no protein ID occurs twice there is nothing to choose, so the step is run as if pressed.
    shiny::observeEvent(workflow_data$prot_qc_dedup_due, {
      if (!isFALSE(protQcDuplicatesLeft(workflow_data))) return(invisible(NULL))
      workflow_data$prot_qc_dedup_unpressed <- TRUE
      apply_step()
    })
    
    # Revert Duplicate Removal
    installQcUndoGuard(input, "revert_duplicate_removal", workflow_data, undo = function() {
      managed_step$cancel("reverted")
      runProteinDuplicateRemovalRevertObserver(
        workflowData = workflow_data,
        output = output
      )
    })
    
    bindProteinDuplicateRemovalPlot(
      output = output,
      duplicateRemovalPlot = duplicate_removal_plot,
      plotIdentity = duplicate_removal_plot_identity
    )
  })
}
