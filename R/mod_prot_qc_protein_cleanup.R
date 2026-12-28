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

#' @title Protein Accession Cleanup Module
#'
#' @description A Shiny module for performing protein accession cleanup.
#'
#' @name mod_prot_qc_protein_cleanup
#' @param id,proteinObject Runtime inputs used by this function; see the usage section for accepted values.
NULL

#' @rdname mod_prot_qc_protein_cleanup
#' @export
#' @importFrom shiny NS tagList tabPanel br fluidRow column wellPanel h4 p hr textInput helpText div icon strong textOutput verbatimTextOutput selectInput actionButton plotOutput
mod_prot_qc_protein_cleanup_ui <- function(id) {
  ns <- shiny::NS(id)
  
  shiny::tabPanel(
    "Accession Cleanup",
    shiny::br(),
    shiny::fluidRow(
      shiny::column(4,
        shiny::wellPanel(
          shiny::h4("Best Protein Accession Selection"),
          shiny::p("Choose the best protein accession for ambiguous mappings using FASTA metadata."),
          shiny::p("Rows that name only one protein stay as they are, except that isoforms of the same protein are merged."),
          shiny::hr(),
          
          shiny::textInput(ns("delimiter"), 
            "Protein ID Delimiter", 
            value = ";",
            width = "100%"
          ),
          shiny::helpText("Character separating multiple protein IDs (default: ';')"),
          
          # Detected delimiters info box
          shiny::div(
            class = "qc-info-box qc-info-box-blue",
            shiny::icon("info-circle", style = "colour: #2196F3;"),
            shiny::strong(" Detected Delimiters in Your Data:"),
            shiny::br(),
            shiny::textOutput(ns("detected_delimiters"), inline = TRUE)
          ),
          
          # Sample protein IDs display
          shiny::div(
            class = "qc-info-box qc-info-box-mono",
            shiny::icon("list", style = "colour: #9E9E9E;"),
            shiny::strong(" Sample Protein IDs:"),
            shiny::br(),
            shiny::verbatimTextOutput(ns("sample_protein_ids"))
          ),
          
          shiny::selectInput(ns("aggregation_method"), 
            "Aggregation Method", 
            choices = c("sum", "mean", "median"),
            selected = "mean",
            width = "100%"
          ),
          shiny::helpText("How rows of one protein are combined (default: mean). 'sum' adds the values on the original scale and takes log2 again."),
          
          shiny::hr(),
          shiny::div(
            shiny::actionButton(ns("apply_accession_cleanup"), "Apply Cleanup", 
              class = "btn-primary", width = "48%"),
            shiny::actionButton(ns("revert_accession_cleanup"), "Undo last step", 
              class = "btn-warning", width = "48%", style = "margin-left: 4%")
          )
        )
      ),
      shiny::column(8,
        shiny::verbatimTextOutput(ns("accession_cleanup_results")),
        shiny::br(),
        shinyjqui::jqui_resizable(
          shiny::plotOutput(ns("accession_cleanup_plot"), height = "800px", width = "100%")
        )
      )
    )
  )
}

runProteinAccessionCleanupStep <- function(workflowData,
                                           delimiter,
                                           aggregationMethod,
                                           chooseBestProteinAccessionFn = chooseBestProteinAccession,
                                           nowFn = Sys.time,
                                           logInfoFn = logger::log_info,
                                           logWarnFn = logger::log_warn,
                                           saveRdsFn = saveRDS,
                                           existsFn = exists,
                                           getFn = get) {
  assertProtQcHeadNotNormalised(workflowData) # KIT-182 (VAL-91 D1)
  pending <- if (identical(workflowData$state_manager$current_state, "protein_accession_cleaned"))
    resumeDIAProteinAction(workflowData, "protein_accession_cleaned") else NULL
  if (!is.null(pending)) return(pending)
  assertQcStepNotApplied(workflowData, "protein_accession_cleaned") # KIT-279 (VAL-359 (1))
  # KIT-015: an unmanaged launch runs the registered declaration in process with its production variant.
  entry <- workflowActionSpec("protein_accession_cleanup")
  parameters <- shiny::isolate(qcWithBusControls(list(delimiter = delimiter, aggregation_method = aggregationMethod), workflowData)) # KIT-322
  validateWorkflowActionParameters(entry$name, parameters, workflowExecutionPolicy(FALSE), resolved = FALSE)
  value <- computeDIAReferenceAccessionCleanup(workflowData$state_manager, getDIAStateReference(workflowData$state_manager),
    parameters, variant = entry$default_variant, seqinr = shiny::isolate(workflowData$aa_seq_tbl_final),
    fasta_metadata = shiny::isolate(workflowData$fasta_metadata), now_fn = nowFn)
  return(finishDIAReferenceProteinStep(workflowData, value))
}

updateProteinAccessionCleanupOutputs <- function(output,
                                                 accessionCleanupPlot,
                                                 cleanupResult,
                                                 omicType,
                                                 experimentLabel,
                                                 renderTextFn = shiny::renderText,
                                                 updateProteinFilteringFn = updateProteinFiltering) {
  output$accession_cleanup_results <- renderPeptideQcResultText(cleanupResult$resultText, renderTextFn)

  plotGrid <- publishDIAProteinProgress(cleanupResult, "10_protein_accession_cleaned", omicType,
    experimentLabel, updateProteinFilteringFn, cleanupResult$cleanedS4)
  accessionCleanupPlot(plotGrid)

  invisible(plotGrid)
}

runProteinAccessionCleanupApplyObserver <- function(workflowData,
                                                    delimiter,
                                                    aggregationMethod,
                                                    output,
                                                    accessionCleanupPlot,
                                                    omicType,
                                                    experimentLabel,
                                                    runApplyStepFn = runProteinAccessionCleanupStep,
                                                    updateOutputsFn = updateProteinAccessionCleanupOutputs,
                                                    showNotificationFn = shiny::showNotification,
                                                    removeNotificationFn = shiny::removeNotification,
                                                    logInfoFn = logger::log_info,
                                                    logErrorFn = logger::log_error) {
  withDIAStateScope(getDIAActiveManager(), function() {
  showNotificationFn(
    "Applying protein accession cleanup...",
    id = "accession_cleanup_working",
    duration = NULL
  )

  tryCatch({
    cleanupResult <- runApplyStepFn(
      workflowData = workflowData,
      delimiter = delimiter,
      aggregationMethod = aggregationMethod
    )

    plotGrid <- updateOutputsFn(
      output = output,
      accessionCleanupPlot = accessionCleanupPlot,
      cleanupResult = cleanupResult,
      omicType = omicType,
      experimentLabel = experimentLabel
    )

    logInfoFn("Protein accession cleanup completed")
    removeNotificationFn("accession_cleanup_working")
    skipNotice <- qcSkipNotice("Protein accession cleanup", cleanupResult$resultText)
    showNotificationFn(skipNotice %||% "Protein accession cleanup completed", type = "message")

    list(
      status = "success",
      cleanupResult = cleanupResult,
      plotGrid = plotGrid
    )
  }, error = function(e) {
    errorMessage <- paste("Error in protein accession cleanup:", e$message)
    logErrorFn(errorMessage)
    showQcApplyFailure(e, errorMessage, showNotificationFn) # G3-20
    removeNotificationFn("accession_cleanup_working")

    list(
      status = "error",
      errorMessage = errorMessage
    )
  })
  })
}

runProteinAccessionCleanupRevertStep <- function(workflowData) {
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

runProteinAccessionCleanupRevertObserver <- function(workflowData,
                                                     output,
                                                     runRevertStepFn = runProteinAccessionCleanupRevertStep,
                                                     renderTextFn = shiny::renderText,
                                                     showNotificationFn = shiny::showNotification,
                                                     logInfoFn = logger::log_info,
                                                     logErrorFn = logger::log_error) {
  withDIAStateScope(getDIAActiveManager(), function() {
  tryCatch({
    revertResult <- runRevertStepFn(workflowData = workflowData)
    output$accession_cleanup_results <- renderPeptideQcResultText(revertResult$resultText, renderTextFn)
    logInfoFn(paste("Reverted accession cleanup to", revertResult$previousState))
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

# The two info boxes of the tab (delimiters in the protein ids, sample ids), as the in-memory version of this tab showed them
# (commit 526d7ab8b). Read from the current state's saved protein table by one DuckDB query per box, as `withDIAProteinProgressIds`
# does: the counts are aggregates and the examples a LIMIT, so the table is never loaded. NULL when there is no protein table.
PROTEIN_ID_DELIMITERS <- c(";", ":", ",", "|", "/", "_")

readProteinIdPreviewForCleanup <- function(workflowData) {
  manager <- workflowData$state_manager
  if (is.null(manager)) return(NULL)
  withDIAStateScope(manager, function() {
    spec <- readDIAStateMetadata(manager, getDIAStateReference(manager))$data
    table <- spec$components$protein_quant_table
    if (is.null(table)) return(NULL)
    scope <- newWorkflowTableReadScope(manager$.context$store, table)
    on.exit(releaseWorkflowTableReadScope(scope), add = TRUE)
    assertWorkflowPhysicalTableScope(scope)
    id <- paste0("CAST(", as.character(DBI::dbQuoteIdentifier(scope$connection, spec$slots$protein_id_column)), " AS VARCHAR)")
    query <- function(sql) DBI::dbGetQuery(scope$connection, sql, params = list(duckDbLiteralPath(scope$path)))
    counts <- query(paste0("SELECT ", paste0("count(*) FILTER (WHERE contains(", id, ", '", PROTEIN_ID_DELIMITERS, "')) AS d",
      seq_along(PROTEIN_ID_DELIMITERS), collapse = ", "), " FROM read_parquet(?, hive_partitioning = false)"))
    counts <- stats::setNames(as.numeric(counts[1L, ]), PROTEIN_ID_DELIMITERS)
    has <- paste0("regexp_matches(", id, ", '[;:,|/_]')")
    with_delimiter <- if (any(counts > 0)) query(paste0("SELECT ", id, " FROM read_parquet(?, hive_partitioning = false) WHERE ", has, " LIMIT 7"))[[1L]] else character()
    without_delimiter <- query(paste0("SELECT ", id, " FROM read_parquet(?, hive_partitioning = false) WHERE ", id, " IS NOT NULL AND NOT coalesce(", has,
      ", FALSE) LIMIT ", if (any(counts > 0)) 3L else 10L))[[1L]]
    list(counts = counts, examples = as.character(c(with_delimiter, without_delimiter)))
  })
}

# The text of the two boxes from that read (NULL: the table is not available yet, said in plain words).
buildProteinCleanupIdPreview <- function(preview) {
  if (is.null(preview)) {
    unavailable <- "Not available yet: the protein table has not been loaded."
    return(list(delimiters = unavailable, samples = unavailable))
  }
  found <- preview$counts[preview$counts > 0]
  list(
    delimiters = if (length(found)) paste0(names(found), " (", found, " IDs)", collapse = ", ") else
      "No common delimiters detected (single accessions only)",
    samples = if (length(preview$examples)) paste(preview$examples, collapse = "\n") else "The protein table has no protein IDs."
  )
}

bindProteinAccessionCleanupPlot <- function(output, accessionCleanupPlot, plotIdentity = NULL) {
  output$accession_cleanup_plot <- if (is.null(plotIdentity)) renderPlot({
    req(accessionCleanupPlot())
    grid.draw(accessionCleanupPlot())
  }) else renderPlot({
    req(accessionCleanupPlot())
    grid.draw(accessionCleanupPlot())
  }, alt = function() plotIdentity())
}

mod_prot_qc_protein_cleanup_server <- function(id, workflow_data, experiment_paths = NULL, omic_type, experiment_label) {
  shiny::moduleServer(id, function(input, output, session) {
    
    accession_cleanup_plot <- shiny::reactiveVal(NULL)
    accession_cleanup_plot_identity <- shiny::reactiveVal("Protein accession cleanup summary")
    dropOmicQcOnRestart(workflow_data, output, "protein_qc-cleanup", list(accession_cleanup_plot), "accession_cleanup_results") # G3-01, G1-07
    accession_cleanup_plot_value <- accession_cleanup_plot

    # KIT-015: the managed worker when the session carries a managed application (KIT-008 pattern), else the
    # same registered declaration in process.
    managed_step <- installWorkflowManagedStep(session, input, workflow_data, "protein_accession_cleanup",
      publication = list(experiment_label = experiment_label, experiment_paths = experiment_paths, omic_type = omic_type),
      ui = list(text = "accession_cleanup_results", plot = "accession_cleanup_plot", ack = "workflow_ack", notification = "accession_cleanup_working",
        label = "protein accession cleanup", step_label = "10_protein_accession_cleaned", plot_identity = accession_cleanup_plot_identity),
      deliver = function(result) updateProteinAccessionCleanupOutputs(output = output, accessionCleanupPlot = accession_cleanup_plot_value, cleanupResult = result,
        omicType = omic_type, experimentLabel = experiment_label),
      read_result = readManagedProteinResult)
    
    # The two info boxes follow the current state: read on entering the tab, again after an Apply (the delivered figure
    # changes) and after a Revert (`head_changed`). A read that fails is logged and shown as a plain message.
    head_changed <- shiny::reactiveVal(0L)
    id_preview <- shiny::reactive({
      head_changed()
      accession_cleanup_plot()
      workflow_data$state_update_trigger
      workflow_data$qc_params
      tryCatch(buildProteinCleanupIdPreview(readProteinIdPreviewForCleanup(workflow_data)), error = function(e) {
        logger::log_warn(paste("Accession cleanup info boxes: the protein ids could not be read:", conditionMessage(e)))
        text <- "Not available: the protein IDs could not be read."
        list(delimiters = text, samples = text)
      })
    })
    output$detected_delimiters <- shiny::renderText(id_preview()$delimiters)
    output$sample_protein_ids <- shiny::renderText(id_preview()$samples)

    # Step 2: Protein Accession Cleanup (chunk 19)
    shiny::observeEvent(input$apply_accession_cleanup, {
      if (!is.null(workflowSessionApplication(session))) {
        if (!protQcManagedApplyAllowed(workflow_data, "protein accession cleanup", "protein_accession_cleaned", managed_step)) return(invisible(NULL)) # KIT-182, KIT-279
        managed_step$apply(qcWithBusControls(list(delimiter = input$delimiter, aggregation_method = input$aggregation_method), workflow_data)) # KIT-322
        return(invisible(NULL))
      }
      runProteinAccessionCleanupApplyObserver(
        workflowData = workflow_data,
        delimiter = input$delimiter,
        aggregationMethod = input$aggregation_method,
        output = output,
        accessionCleanupPlot = accession_cleanup_plot,
        omicType = omic_type,
        experimentLabel = experiment_label
      )
    })
    
    # Revert Accession Cleanup
    installQcUndoGuard(input, "revert_accession_cleanup", workflow_data, undo = function() {
      managed_step$cancel("reverted")
      runProteinAccessionCleanupRevertObserver(
        workflowData = workflow_data,
        output = output
      )
      head_changed(shiny::isolate(head_changed()) + 1L)
    })

    bindProteinAccessionCleanupPlot(
      output = output,
      accessionCleanupPlot = accession_cleanup_plot,
      plotIdentity = accession_cleanup_plot_identity
    )
  })
}
