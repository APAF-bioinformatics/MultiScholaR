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

#' Proteomics Workflow UI Module
#'
#' @description Main UI for the proteomics workflow interface
#'
#' @param id Module ID
#'
#' @importFrom shiny NS tagList fluidRow column wellPanel h4 uiOutput tabsetPanel
#' @importFrom shiny tabPanel icon br conditionalPanel div hr
#' @importFrom shiny actionButton sliderInput numericInput plotOutput radioButtons
#' @importFrom shiny textAreaInput checkboxGroupInput textInput downloadButton
#' @importFrom shiny verbatimTextOutput h3 p
#' @importFrom DT DTOutput
#' @export
mod_proteomics_ui <- function(id) {
  # KIT-102: the shared shell (mod_omic_workflow.R) under the proteomics configuration.
  mod_omic_workflow_ui(id, omicGuiConfig("proteomics"))
}

#' Proteomics Workflow Server
#'
#' @description Server logic for the proteomics workflow interface
#'
#' @param id Module ID
#' @param project_dirs Project directory structure from setupDirectories
#' @param omic_type The omics type (should be "proteomics")
#' @param experiment_label The experiment label for this analysis
#' @param volumes Volumes for shinyFiles
#'
#' @importFrom shiny moduleServer reactive reactiveValues observeEvent req reactiveVal
#' @importFrom logger log_info log_error
#' @export
mod_proteomics_server <- function(id, project_dirs, omic_type, experiment_label, volumes = NULL) {
  # KIT-102: the shared shell (mod_omic_workflow.R) under the proteomics configuration.
  mod_omic_workflow_server(id, project_dirs, omic_type, experiment_label, volumes, omicGuiConfig("proteomics"))
}

# ------------------------------------------------------------------------------------------------
# The shell's proteomics extras (component `peptide_checkpoint`, omicGuiComponents): the DIA peptide checkpoint's
# open and save, the native-restore QC trigger and the aa_seq_tbl_final resume, moved unchanged from the
# pre-KIT-102 mod_proteomics_ui/server. They live in the shell's namespace.
# ------------------------------------------------------------------------------------------------

#' The peptide-checkpoint parts, named by the tab they belong to: a saved checkpoint is opened on Import, under
#' "Optional", and saved on Quality control, under "More". The ids and the one server are those of the former panel.
#' @param ns The shell's namespace function.
#' @noRd
protPeptideCheckpointUi <- function(ns) {
  # KIT-370: the server hides each part on a non-DIA route.
  fold <- function(id, title, ...) shiny::div(id = ns(id), shiny::tags$details(shiny::tags$summary(title), ...))
  list(
    setup_import = fold("peptide_checkpoint_panel", "Optional: open a saved peptide checkpoint (DIA)",
      if (requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()) {
        shiny::tagList(
          shinyFiles::shinyFilesButton(ns("peptide_checkpoint_file"), "Choose checkpoint",
            "Choose a peptide checkpoint", multiple = FALSE),
          chooserPathInput(ns, "peptide_checkpoint_typed") # KIT-380 (DRAFT)
        )
      } else {
        shiny::fileInput(ns("peptide_checkpoint_upload"), "Checkpoint archive", accept = ".msdia.tar")
      },
      shiny::actionButton(ns("open_peptide_checkpoint"), "Open peptide checkpoint"),
      shiny::helpText("Open a checkpoint to resume peptide QC from a saved peptide stage and its history."),
      shiny::verbatimTextOutput(ns("peptide_checkpoint_status"))
    ),
    quality_control = fold("peptide_checkpoint_save_panel", "More: save a peptide checkpoint (DIA)",
      # KIT-370: Save starts hidden; the server shows it on a DIA route once the design is complete.
      shinyjs::hidden(shiny::actionButton(ns("save_peptide_checkpoint"), "Save peptide checkpoint")),
      shiny::helpText("Saves the selected peptide stage and its history."),
      shiny::verbatimTextOutput(ns("peptide_checkpoint_save_status"))
    )
  )
}

#' The extras' server: the native-restore QC trigger, the checkpoint save and open, and the aa_seq_tbl_final resume.
#' @param input,output,session The shell's.
#' @param context The shell's context: `workflow_data`, `experiment_paths` and `qc_trigger`.
#' @noRd
protPeptideCheckpointServer <- function(input, output, session, context) {
  workflow_data <- context$workflow_data
  experiment_paths <- context$experiment_paths
  qc_trigger <- context$qc_trigger
  shiny::observeEvent(workflow_data$native_session_restored, {
    qc_trigger(TRUE)
  }, ignoreNULL = TRUE)

  # KIT-370: the route is read from the state owner (as registerOmicQcShell does), not from the bus. Before the import
  # the panel shows with Open and Choose only; after a non-DIA import it is hidden; on DIA, Save shows once the design is
  # complete. A re-import rewrites processing_log$setup_import and the owner changes its type in place, so both are read.
  shiny::observe({
    workflow_data$processing_log
    workflow_data$state_update_trigger
    status <- workflow_data$tab_status
    imported <- identical(status$setup_import, "complete")
    route <- tryCatch(workflow_data$state_manager$workflow_type, error = function(e) NULL)
    on_dia <- imported && identical(route, "DIA")
    if (imported && !is.null(route) && !on_dia) {
      shinyjs::hide("peptide_checkpoint_panel")
    } else {
      shinyjs::show("peptide_checkpoint_panel")
    }
    # "More" on Quality control holds nothing until there is something to save: it is hidden until then
    if (on_dia && identical(status$design_matrix, "complete")) {
      shinyjs::show("peptide_checkpoint_save_panel")
      shinyjs::show("save_peptide_checkpoint")
    } else {
      shinyjs::hide("peptide_checkpoint_save_panel")
      shinyjs::hide("save_peptide_checkpoint")
    }
  })

  checkpoint_status <- shiny::reactiveVal("")
  output$peptide_checkpoint_status <- shiny::renderText(checkpoint_status())
  output$peptide_checkpoint_save_status <- shiny::renderText(checkpoint_status())
  checkpoint_chooser <- NULL
  if (requireNamespace("shinyFiles", quietly = TRUE) && !is_test_mode()) {
    # KIT-380: the user's home folder leads the places; Browse and the path box set one chosen file.
    shinyFiles::shinyFileChoose(input, "peptide_checkpoint_file", roots = chooserDefaultVolumes,
      session = session, filetypes = "tar")
    checkpoint_chooser <- registerChooserFilePath(input, session, "peptide_checkpoint_file",
      "peptide_checkpoint_typed", chooserDefaultVolumes, "tar")
  }
  shiny::observeEvent(input$save_peptide_checkpoint, {
    if (workflowPressRefused(session)) return(invisible(NULL))
    tryCatch({
      published <- saveDIAPeptideCheckpoint(workflow_data, session, experiment_paths)
      markSessionExported(workflow_data, session) # G1-36: the checkpoint opens this work again
      checkpoint_status(paste("Checkpoint saved:", published$archive_path))
    }, error = function(error) {
      checkpoint_status(paste("Checkpoint save failed:", conditionMessage(error)))
      logger::log_error(paste("Peptide checkpoint save failed:", conditionMessage(error)))
    })
  })
  asked <- NULL # the checkpoint the question was about
  open_checkpoint <- function(replace = FALSE, chosen = NULL) {
    # KIT-380: the box's text is read when the button is clicked; a refused text opens nothing.
    if (!is.null(checkpoint_chooser) && !isTRUE(checkpoint_chooser$sync())) return(invisible(NULL))
    tryCatch({
      path <- NULL
      if (!is.null(checkpoint_chooser)) {
        path <- checkpoint_chooser$path()
      } else path <- input$peptide_checkpoint_upload$datapath
      if (is.null(path) || !file.exists(path)) stop("choose a peptide checkpoint first")
      if (!is.null(chosen)) path <- chosen
      asked <<- path
      state <- openDIAPeptideCheckpoint(path, workflow_data, session, experiment_paths, replace)
      status <- workflow_data$tab_status
      status$setup_import <- "complete"
      status$design_matrix <- "complete"
      status$quality_control <- "in_progress"
      workflow_data$tab_status <- status
      markSessionExported(workflow_data, session) # the opened work is the file's
      shiny::updateTabsetPanel(session, "workflow_tabs", selected = "qc")
      checkpoint_status(paste("Checkpoint opened:", state))
    }, prot_session_confirm = function(condition) {
      file <- asked
      askOmicDaSessionReplace(session, conditionMessage(condition), function() open_checkpoint(TRUE, file))
    }, error = function(error) {
      checkpoint_status(if (inherits(error, "trx_session_refused")) conditionMessage(error) else
        paste("Checkpoint open failed:", conditionMessage(error)))
      logger::log_error(paste("Peptide checkpoint open failed:", conditionMessage(error)))
    })
  }
  shiny::observeEvent(input$open_peptide_checkpoint, {
    if (workflowPressRefused(session, any_step = TRUE)) return(invisible(NULL))
    open_checkpoint()
  })
  # The on-disk DIA state manager is attached at import (initializeDIANativeImport, KIT-011); the
  # capacity-trial session of the PERF era is gone.

  # Load aa_seq_tbl_final from scripts directory if resuming session
  if (!is.null(experiment_paths) && !is.null(experiment_paths$source_dir)) {
    aa_seq_file_path <- file.path(experiment_paths$source_dir, "aa_seq_tbl_final.RDS")
    if (file.exists(aa_seq_file_path)) {
      log_info("Loading existing aa_seq_tbl_final from scripts directory for session resumption")
      tryCatch(
        {
          aa_seq_tbl_final <- readRDS(aa_seq_file_path)
          workflow_data$aa_seq_tbl_final <- aa_seq_tbl_final
          log_info(sprintf("Successfully loaded aa_seq_tbl_final with %d sequences", nrow(aa_seq_tbl_final)))
        },
        error = function(e) {
          log_warn(paste("Error loading aa_seq_tbl_final:", e$message))
        }
      )
    }
  }
  invisible(NULL)
}
