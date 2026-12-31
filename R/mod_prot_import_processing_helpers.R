buildProtImportProcessingModal <- function(ns, initialStatus = "Initialising...") {
  shiny::modalDialog(
    title = shiny::tagList(
      shiny::icon("cog", class = "fa-spin")
      , " Processing Data"
    )
    , shiny::tags$div(
        style = "text-align: center; padding: 20px;"
        , shiny::tags$div(
            style = "font-size: 48px; color: #3c8dbc; margin-bottom: 20px;"
            , shiny::icon("spinner", class = "fa-spin fa-pulse")
          )
        , shiny::tags$div(
            id = ns("processing_status_text")
            , role = "status", style = "font-size: 16px;"
            , initialStatus
          )
        , shiny::tags$div(
            style = "margin-top: 15px; font-size: 12px; color: #999;"
            , "Please wait while your data is being processed."
          )
      )
    , footer = NULL
    , size = "s"
    , easyClose = FALSE
  )
}

updateProtImportProcessingStatus <- function(
    statusText
    , updateHtml = shinyjs::html
    , messageFn = message
) {
  messageFn(sprintf("[mod_prot_import] %s", statusText))
  updateHtml("processing_status_text", statusText)
}

importProtImportDataByFormat <- function(
    format
    , searchResultsPath
    , input
    , importDiann = importDIANNData
    , importSpectronaut = importSpectronautData
    , importFragpipe = importFragPipeData
    , importMaxquant = importMaxQuantData
    , importPdTmt = importProteomeDiscovererTMTData
    , logError = logger::log_error
    , psmRollup = NULL
    , unreadChannels = NULL
    , repeatedPlexes = NULL
) {
  # KIT-102 P2: the reading is the core's importProteomicsData; this GUI-side name maps the inputs to its options.
  importProteomicsData(
    format = format
    , path = searchResultsPath
    , options = list(
        quantity_type = input$spectronaut_quantity
        , use_maxlfq = input$fragpipe_use_maxlfq
        , use_lfq = input$maxquant_use_lfq
        , filter_contaminants = input$maxquant_filter_contaminants
        , filter_identified_by_site = input$maxquant_filter_site
        , filter_fragpipe_contaminants = input$fragpipe_filter_contaminants
        , psm_rollup = psmRollup
        , unread_channels = unreadChannels
        , repeated_plexes = repeatedPlexes
      )
    , readers = list(
        diann = importDiann
        , spectronaut = importSpectronaut
        , fragpipe = importFragpipe
        , maxquant = importMaxquant
        , pd_tmt = importPdTmt
      )
    , logError = logError
  )
}

sanitizeProtImportRunNames <- function(
    workflowData
    , runCol
    , makeCleanNames = janitor::make_clean_names
    , logInfo = logger::log_info
    , showNotification = shiny::showNotification
) {
  table <- getDIAOwnedPayload(workflowData, "data_tbl")
  if (is.null(runCol) || !(runCol %in% names(table))) {
    return(FALSE)
  }

  sanitized <- sanitizeProtImportTable(table, runCol, makeCleanNames)
  workflowData <- setDIAOwnedPayload(workflowData, "data_tbl", sanitized$data)

  logInfo(sprintf("Sanitized %d unique sample names.", sanitized$count))
  if (!is.null(sanitized$example)) showNotification(protImportSanitizedText(sanitized$example), type = "message")

  TRUE
}

#' Refuse a label-free or TMT import whose table Save Design could not reshape, before any import state is written.
#' Not with a mixed-species FASTA: its organism filter can still remove the rows, and the design step checks what is left.
#' @param result A reader's result.
#' @noRd
refuseProtImportRepeatedIds <- function(result, format, mixedSpeciesFasta = FALSE) {
  if (isTRUE(mixedSpeciesFasta) || !isTRUE(workflowTypeForImportFormat(format, result$data_type) %in% c("LFQ", "TMT"))) {
    return(invisible(NULL))
  }
  text <- protRepeatedIdText(result$data, result$column_mapping$protein_col, result$column_mapping$run_col)
  if (!is.null(text)) rlang::abort(text, class = "prot_import_repeated_id", call = NULL)
  invisible(NULL)
}

applyProtImportResultToWorkflow <- function(
    workflowData
    , dataImportResult
    , format
    , fastaPath
    , sanitizeNames = FALSE
    , logInfo = logger::log_info
    , showNotification = shiny::showNotification
    , sanitizeRunNames = sanitizeProtImportRunNames
) {
  # KIT-402 (DRAFT; owner sets wording): the interim guard's backstop. A table with no workflow type (for example a
  # peptide-level table of a format that has no peptide route) is refused here, before any import state is written;
  # it was typed "LFQ" and failed at Save Design.
  if (is.na(workflowTypeForImportFormat(format, dataImportResult$data_type))) {
    rlang::abort(paste0("This file has peptide-level quantities, which this version of MultiScholaR cannot analyse yet. ",
        "Please export protein quantities, with one row per protein group and run, and import that file instead."),
      class = "prot_import_peptide_table_unsupported", call = NULL)
  }
  # B5: before anything of the earlier data is replaced.
  rememberProtDesignBeforeImport(workflowData)
  manager <- getDIAActiveManager()
  # KIT-020: every format the owner serves (DIA-NN and the protein-level readers) takes the owned path.
  candidate <- inherits(manager, "DIAStateAdapter") && !is.na(workflowTypeForImportFormat(format, dataImportResult$data_type))
  if (candidate) {
    table <- prepareDIAParserTable(dataImportResult$data)
    if (isTRUE(sanitizeNames)) {
      sanitized <- sanitizeProtImportTable(table, dataImportResult$column_mapping$run_col)
      table <- sanitized$data
      if (!is.null(sanitized$count)) {
        logInfo(sprintf("Sanitized %d unique sample names.", sanitized$count))
        if (!is.null(sanitized$example)) showNotification(protImportSanitizedText(sanitized$example), type = "message")
      }
      sanitized <- NULL
    }
    workflowData <- setDIAOwnedPayload(workflowData, "data_tbl", table)
    recordDIAImportMetadata(manager, table, dataImportResult, workflowData$data_tbl)
    table <- NULL
  } else workflowData <- setDIAOwnedPayload(workflowData, "data_tbl", dataImportResult$data)
  workflowData$data_format <- format
  workflowData$data_type <- dataImportResult$data_type
  workflowData$column_mapping <- dataImportResult$column_mapping

  if (isTRUE(sanitizeNames) && !candidate) {
    logInfo("Sanitizing sample names using janitor::make_clean_names()...")
    sanitizeRunNames(
      workflowData = workflowData
      , runCol = dataImportResult$column_mapping$run_col
      , logInfo = logInfo
      , showNotification = showNotification
    )
  }

  workflowData$data_cln <- workflowData$data_tbl

  # KIT-046: a DIA-NN import keeps the route type the entry point set on the manager (`DIA` or `DIA_LIMPA`;
  # on an owner it is the store's identity); every other format's type follows the format.
  manager_type <- tryCatch(workflowData$state_manager$workflow_type, error = function(e) NULL)
  workflowType <- if (identical(format, "diann") && identical(manager_type, "DIA_LIMPA")) "DIA_LIMPA" else workflowTypeForImportFormat(format, dataImportResult$data_type)
  workflowData$state_manager$setWorkflowType(workflowType)
  workflowData$fasta_file_path <- fastaPath
  showOmicsDesignDataPending(workflowData, showNotification)

  invisible(workflowType)
}

finalizeProtImportSetupState <- function(
    workflowData
    , dataImportResult
    , format
    , searchFilename
    , fastaFilename
    , taxonId
    , organismName
    , mixedSpeciesFasta = FALSE
    , now = Sys.time
) {
  summary <- dataImportResult$import_summary %||% describeProtImportData(dataImportResult)

  workflowData$taxon_id <- taxonId
  workflowData$organism_name <- organismName
  # VAL-1184 D4: in memory only; the import's input-file record writes the head at once (no extra store entry)
  recordWorkflowOrganism(shiny::isolate(workflowData$state_manager), taxonId, organismName, publish = FALSE)

  timestamp <- now()

  if (!isTRUE(mixedSpeciesFasta)) {
    workflowData$mixed_species_analysis <- list(
      enabled = FALSE,
      selected_taxon_id = taxonId,
      selected_organism = organismName,
      organism_distribution = NULL,
      organism_mapping = NULL,
      filter_applied_at_import = FALSE,
      timestamp = timestamp
    )
  }

  workflowData$processing_log$setup_import <- list(
    timestamp = timestamp,
    search_file = searchFilename,
    detected_format = format,
    data_type = dataImportResult$data_type,
    fasta_file = fastaFilename,
    taxon_id = taxonId,
    organism = organismName,
    n_rows = summary$n_rows,
    n_runs = summary$n_runs,
    n_proteins = summary$n_proteins,
    n_peptides = summary$n_peptides
  )
  # For the Data Summary: the quantity read (FragPipe, MaxQuant) and the TMT plexes.
  workflowData$processing_log$setup_import$import_options <- summary$import_options
  workflowData$processing_log$setup_import$tmt_plexes <- summary$tmt_plexes
  workflowData$processing_log$setup_import$tmt_unused_plexes <- summary$tmt_unused_plexes

  invisible(workflowData$processing_log$setup_import)
}

completeProtImportSuccessState <- function(
    workflowData
    , localData
    , dataImportResult
    , format
    , complete = function(notify) completeOmicImport(workflowData, omicGuiConfig("proteomics"),
        omicImportSourcePanel("proteomics")$design_status, notify)
    , removeModal = shiny::removeModal
    , showNotification = shiny::showNotification
    , messageFn = message
    , designSaved = FALSE
) {
  # KIT-102 W6: the import frame's completion helper makes today's single write (setup_import complete, design_matrix
  # pending). Its notification is not used: the modal closes and the success text shows below, after the log lines.
  # KIT-250: while the organism dialog is open the import is not complete; Confirm completes it.
  waiting <- isTRUE(localData$waiting_for_organism_selection)
  workflowData$import_stamp <- basename(tempfile("import-")) # G1-36: a new import is work that was not exported
  if (waiting) {
    localData$design_saved <- isTRUE(designSaved) # for the sentence said after the organism is confirmed
    updated_status <- workflowData$tab_status
    updated_status$setup_import <- "incomplete"
    workflowData$tab_status <- updated_status
  } else {
    updated_status <- complete(notify = FALSE)
    endSessionFilledOptions(workflowData) # only a completed import: a failed one leaves the loaded options
  }

  messageFn("========================================")
  messageFn("[mod_prot_import] Data import completed successfully!")
  messageFn(sprintf(
    "[mod_prot_import] Rows: %d, Proteins: %s, Format: %s",
    dataImportResult$import_summary$n_rows %||% nrow(dataImportResult$data),
    workflowData$processing_log$setup_import$n_proteins,
    format
  ))
  messageFn("========================================")

  if (!waiting) {
    removeModal()
    if (isTRUE(designSaved)) {
      showNotification(paste("Data import successful!", OMIC_SAVED_DESIGN_KEPT_TEXT), type = "message", duration = 15)
    } else {
      showNotification("Data import successful!", type = "message")
    }
  } else {
    messageFn("[mod_prot_import] Waiting for organism selection from user...")
  }

  localData$processing <- FALSE

  invisible(updated_status)
}

#' The text under the Import button after an import stopped.
#' @noRd
protImportStoppedText <- function(errorMessage) {
  paste0("The import stopped: ", sub("[[:space:]]*[.]?[[:space:]]*$", "", errorMessage), ". Nothing was imported.")
}

#' The text shown when a second import is refused because the project keeps its route.
#' @noRd
PROT_IMPORT_ROUTE_FIXED_TEXT <- paste0(
  "This project already holds an imported file, and a project keeps the file type and DIA-NN workflow of its first import. ",
  "To use another one, close and restart the app, then start a new project with a new experiment label. ",
  "Your current analysis is unchanged."
)

resetProtImportWorkflowStateOnError <- function(
    workflowData
    , localData
    , errorMessage
    , logError = logger::log_error
    , removeModal = shiny::removeModal
    , showNotification = shiny::showNotification
    , messageFn = message
    , earlierImport = NULL
) {
  messageFn("========================================")
  messageFn(sprintf("[mod_prot_import] ERROR: %s", errorMessage))
  messageFn("========================================")

  logError(paste("Error during data import:", errorMessage))
  removeModal()
  showNotification(paste("Error:", errorMessage), type = "error", duration = 10)
  # The reason stays on the page (under the Import button) until the next import.
  localData$import_error <- if (is.null(earlierImport)) protImportStoppedText(errorMessage) else
    protImportEarlierKeptText(errorMessage)
  localData$processing <- FALSE
  # KIT-250: a failed import leaves no organism dialog waiting (removeModal above closed any).
  localData$waiting_for_organism_selection <- FALSE
  localData$organism_unconfirmed <- FALSE

  # A failed second import keeps the project as it was; only a failed first import is cleared.
  if (!is.null(earlierImport)) {
    lost <- restoreProtImportState(workflowData, localData, earlierImport)
    if (length(lost)) localData$import_error <- protImportEarlierKeptText(errorMessage, lost)
    return(invisible(shiny::isolate(workflowData$tab_status)))
  }
  invisible(clearProtImportWorkflowState(workflowData))
}

#' The text shown when a second import failed.
#' @noRd
protImportEarlierKeptText <- function(errorMessage, lost = character()) {
  paste0("The new file was not imported: ", sub("[[:space:]]*[.]?[[:space:]]*$", "", errorMessage), ". ",
    protImportEarlierStateText(lost))
}

#' What became of the earlier import: kept, or the files that could not be put back.
#' @noRd
protImportEarlierStateText <- function(lost = character()) {
  if (!length(lost)) return("Your earlier import is unchanged.")
  sprintf("Your earlier import could not be fully restored: %s could not be put back. Import the earlier data again.",
    paste(basename(lost), collapse = ", "))
}

#' @noRd
PROT_IMPORT_EARLIER_KEPT_ORGANISM_TEXT <- paste(
  "The new file was not imported: no organism was chosen. Your earlier import is unchanged.")

#' Why an organism's taxonomy number cannot be used, or NULL. An empty box is allowed; with 'Mixed species FASTA'
#' the organism is chosen in the window that follows.
#' @noRd
protImportTaxonProblem <- function(taxonId, mixedSpeciesFasta) {
  if (isTRUE(mixedSpeciesFasta) || length(taxonId) != 1L || is.na(taxonId)) return(NULL)
  if (taxonId >= 1 && taxonId == round(taxonId)) return(NULL)
  sprintf("Taxonomy ID %s is not an NCBI taxonomy number. Enter the NCBI taxonomy number, for example 9606 for human.",
    format(taxonId, scientific = FALSE))
}

#' Whether the project already holds an import (from a search file or a saved design folder).
#' @noRd
protImportHoldsImport <- function(workflowData) {
  any(vapply(c("data_tbl", "data_cln", "design_matrix"),
    function(field) !is.null(shiny::isolate(workflowData[[field]])), logical(1)))
}

#' The bus fields an import writes before it can still fail.
#' @noRd
PROT_IMPORT_KEPT_FIELDS <- c("data_tbl", "data_cln", "data_format", "data_type", "column_mapping", "fasta_file_path",
  "aa_seq_tbl_final", "fasta_metadata", "config_list", "processing_log", "tab_status", "taxon_id", "organism_name",
  "uniprot_mapping", "uniparc_mapping", "organism_distribution", "mixed_species_analysis", "state_manager")

#' What the state owner keeps beside its record.
#' @noRd
PROT_IMPORT_KEPT_NOTES <- c("normalisation_undone", "kit247_design_compared", "pending_provenance", "import_metadata_cache",
  "native_extra_references", "native_metadata_reference", "input_file_leases", "input_files_ready")

#' What a failed second import must put back: the bus fields, the state owner's type and record, what the panel keeps,
#' and the project files an import overwrites.
#' @noRd
snapshotProtImportState <- function(workflowData, localData, experimentPaths = NULL) {
  manager <- shiny::isolate(workflowData$state_manager)
  owner <- inherits(manager, "DIAStateAdapter")
  fields <- setdiff(unique(c(PROT_IMPORT_KEPT_FIELDS, names(omicGuiConfig("proteomics")$shell$bus), OMIC_RESTART_DERIVED,
    "design_matrix", "contrasts_tbl", "ruv_control_list", "ruv_correction_selected", "ruv_run_failed")),
    c("analysis_restart", "analysis_undone", "state_update_trigger", "import_restored"))
  files <- c(
    if (!is.null(experimentPaths$source_dir)) file.path(experimentPaths$source_dir,
      c("aa_seq_tbl_final.RDS", "fasta_metadata.RDS", "psm_rollup_counts.tsv", "config.ini")),
    if (!is.null(experimentPaths$results_dir)) file.path(experimentPaths$results_dir, "cache", "aa_seq_tbl.RDS"))
  copies <- vapply(files, function(path) {
    if (!file.exists(path)) return(NA_character_)
    copy <- tempfile("kept-import-")
    if (file.copy(path, copy)) copy else NA_character_
  }, character(1))
  # Whether each file was there is kept apart from its copy: a file that could not be copied is left as it is.
  existed <- vapply(files, file.exists, logical(1))
  list(
    fields = lapply(stats::setNames(nm = fields),
      function(field) shiny::isolate(workflowData[[field]])),
    type = tryCatch(manager$workflow_type, error = function(e) NULL),
    record = if (owner) manager$.context$snapshot,
    notes = if (owner) lapply(stats::setNames(nm = PROT_IMPORT_KEPT_NOTES), function(note) manager$.context[[note]]),
    local = lapply(stats::setNames(nm = c("psm_rollup", "organism_distribution", "organism_mapping")),
      function(field) shiny::isolate(localData[[field]])),
    files = files, copies = copies, existed = existed
  )
}

#' Delete the temporary file copies of a snapshot that is no longer needed.
#' @noRd
dropProtImportSnapshotCopies <- function(snapshot) {
  copies <- snapshot$copies[!is.na(snapshot$copies)]
  if (length(copies)) unlink(path.expand(as.character(copies)), expand = FALSE)
  invisible(NULL)
}

#' @noRd
restoreProtImportState <- function(workflowData, localData, snapshot) {
  for (field in names(snapshot$fields)) workflowData[[field]] <- snapshot$fields[[field]]
  for (field in names(snapshot$local)) localData[[field]] <- snapshot$local[[field]]
  manager <- shiny::isolate(workflowData$state_manager)
  if (!is.null(snapshot$record) && !identical(manager$.context$snapshot, snapshot$record)) {
    publishDIAStateHead(manager$.context, snapshot$record)
  }
  if (!is.null(snapshot$notes)) {
    for (note in names(snapshot$notes)) manager$.context[[note]] <- snapshot$notes[[note]]
  }
  if (!is.null(snapshot$type) && !identical(manager$workflow_type, snapshot$type)) {
    manager$setWorkflowType(snapshot$type)
  }
  lost <- character()
  for (i in seq_along(snapshot$files)) {
    if (!snapshot$existed[[i]]) {
      unlink(path.expand(as.character(snapshot$files[[i]])), expand = FALSE)
    } else if (is.na(snapshot$copies[[i]]) || !file.copy(snapshot$copies[[i]], snapshot$files[[i]], overwrite = TRUE)) {
      logger::log_warn(paste("The file could not be restored and is left as it is:", snapshot$files[[i]]))
      lost <- c(lost, unname(snapshot$files[[i]]))
    }
  }
  dropProtImportSnapshotCopies(snapshot)
  # The design and differential analysis pages show the kept import again (`import_restored`).
  workflowData$import_restored <- (shiny::isolate(workflowData$import_restored) %||% 0L) + 1L
  invisible(lost)
}

#' The workflow fields an import writes, cleared, and `setup_import` written `incomplete`: the error path's
#' clearing (`resetProtImportWorkflowStateOnError`), shared with the organism dialog's Cancel (KIT-250).
#' @return The new statuses, invisibly.
#' @noRd
clearProtImportWorkflowState <- function(workflowData) {
  clearOmicsDesignDataPending()
  workflowData$data_tbl <- NULL
  workflowData$data_format <- NULL
  workflowData$data_type <- NULL
  workflowData$column_mapping <- NULL
  workflowData$data_cln <- NULL
  workflowData$fasta_file_path <- NULL
  workflowData$aa_seq_tbl_final <- NULL
  workflowData$config_list <- NULL
  workflowData$processing_log$setup_import <- NULL
  updated_status <- workflowData$tab_status
  updated_status$setup_import <- "incomplete"
  workflowData$tab_status <- updated_status

  invisible(updated_status)
}
